"""De novo structural variants, repeat-associated breakends and TE insertions."""
import argparse
import gzip
from pathlib import Path
import subprocess
import tempfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data' / 'wgs'
OUT = ROOT / 'results' / 'wgs'
STRAINS = ['WT', 'PY9248']
SV_TYPES = {False: ['BND', 'INS', 'DEL', 'INS_DUP', 'INV', 'SPLIT_DUP'],
            True: ['BND', 'INS', 'DEL', 'INS_DUP']}
SV_LABELS = {'BND': 'Translocation', 'INS': 'Insertion', 'DEL': 'Deletion',
             'INS_DUP': 'Insertion\nDuplication', 'INV': 'Inversion',
             'SPLIT_DUP': 'Split\nDuplication'}
# Repeat and TE categories displayed in Figure 4.
REPEAT_CLASSES = ['(AT)n', '(G)n', '(TA)n', 'CER8-I_CE', 'CERP16', 'CeRep55',
                  'Helitron2_CE', 'HelitronY1A_CE', 'HelitronY4_CE', 'MINISAT1_CE',
                  'PALTA3_CE', 'PALTTAA3_CE', 'RC123', 'TIR9TA1C_CE', 'Tc1', 'Tc3',
                  'Tc4', 'Tc5', 'Tc6']
TE_FAMILIES = ['CELE46B', 'HAT3', 'HELICOPY1', 'LONGPAL3', 'PALTTAA2', 'RTE1',
               'Tc1', 'Tc3', 'Tc4', 'Tc7']
BLAST_COLUMNS = ['query', 'subject', 'identity', 'alignment_length', 'mismatches',
                 'gap_opens', 'qstart', 'qend', 'sstart', 'send', 'evalue', 'bit_score']


def read_vcf(path):
    """Read original pbsv calls, including non-PASS calls as in the study."""
    with gzip.open(path, 'rt') as handle:
        header = next(i for i, line in enumerate(handle) if line.startswith('#CHROM'))
    v = pd.read_csv(path, sep='\t', skiprows=header)
    # Original pbsv genotype and event-type interpretation (single-sample VCF).
    v['Homozygous'] = v.iloc[:, -1].str.startswith('1').astype(bool)
    v['Type'] = v.ID.str[5:].str.replace('.DUP', '_DUP', regex=False).str.split('.').str[0]
    for key in ['END', 'SVLEN']:
        v[key] = pd.to_numeric(v.INFO.str.extract(r'(?:^|;)' + key + r'=([^;]+)')[0])
    return v


def novel_variants(p0, f30):
    """Remove ancestral SVs of the same type by inclusive interval overlap.

    Extend imprecise intervals by the absolute SV length on both sides.
    Breakends are matched by the original pbsv ID, not by interval overlap.
    """
    keep = pd.Series(True, index=f30.index)
    bnd = f30.Type.eq('BND')
    keep.loc[bnd] = (~f30.loc[bnd, 'ID'].isin(p0.loc[p0.Type.eq('BND'), 'ID'])).to_numpy(dtype=bool)
    for (chrom, kind), x in f30.loc[~bnd].groupby(['#CHROM', 'Type']):
        y = p0[(p0['#CHROM'] == chrom) & (p0.Type == kind)]
        xext = x.SVLEN.abs().where(x.INFO.str.startswith('IMP'), 0)
        yext = y.SVLEN.abs().where(y.INFO.str.startswith('IMP'), 0)
        overlap = (((x.POS - xext).to_numpy()[:, None] <= (y.END + yext).to_numpy()) &
                   ((x.END + xext).to_numpy()[:, None] >= (y.POS - yext).to_numpy()))
        keep.loc[x.index] = ~overlap.any(axis=1)
    return f30.loc[keep].copy()


def annotate_breakends(variants, repeats):
    """Annotate both ends to the nearest repeat boundary, preserving tie order."""
    b = variants[variants.Type.eq('BND')].copy()
    endpoint = b.ID.str.split('-').str[1].str.split(':', expand=True)
    b['CHROM_END'], b['END'] = endpoint[0], endpoint[1].astype(int)
    for label, chrom, pos in [('Start', '#CHROM', 'POS'), ('End', 'CHROM_END', 'END')]:
        distances, classes = [], []
        for c, p in b[[chrom, pos]].itertuples(index=False, name=None):
            coordinates, repeat_class = repeats[c]
            distance = np.abs(coordinates - p).min(axis=1)
            i = distance.argmin()
            distances.append(distance[i])
            classes.append(repeat_class[i])
        b[f'Repeat_Distance_{label}'] = distances
        b[f'Repeat_Class_{label}'] = classes
    return b[['#CHROM', 'POS', 'ID', 'CHROM_END', 'END', 'Homozygous',
              'Repeat_Distance_Start', 'Repeat_Class_Start',
              'Repeat_Distance_End', 'Repeat_Class_End']]


def insertion_queries(v):
    """Homozygous sequence-resolved insertions; retain full VCF ALT sequence."""
    return {f'Insertion:{r["ID"]}:{r["#CHROM"]}:{r["POS"]}': r['ALT']
            for _, r in v[v.Homozygous & v.Type.eq('INS')].iterrows()}


def blast_insertions(queries, reference):
    """Optional regeneration of BLASTN outfmt 6 from the WS279 TE FASTA."""
    frames = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        db = tmp / 'te'
        subprocess.run(['makeblastdb', '-in', str(reference), '-dbtype', 'nucl', '-out', str(db)], check=True)
        for sample, seqs in queries.items():
            if not seqs:
                continue
            fasta, hits = tmp / 'query.fa', tmp / 'hits.tsv'
            fasta.write_text(''.join(f'>{q}\n{s}\n' for q, s in seqs.items()))
            subprocess.run(['blastn', '-query', str(fasta), '-db', str(db), '-out', str(hits),
                            '-outfmt', '6', '-task', 'blastn'], check=True)
            if hits.stat().st_size:
                frames.append(pd.read_csv(hits, sep='\t', names=BLAST_COLUMNS).assign(sample=sample))
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=['sample', *BLAST_COLUMNS])


def classify_insertions(hits, queries):
    """Take the first maximum-bit-score hit per insertion, then require >100 bp."""
    for sample, h in hits.groupby('sample'):
        if sample not in queries or not h['query'].isin(queries[sample]).all():
            raise ValueError(f'BLASTN query absent from de novo homozygous insertions: {sample}')
    best = hits.loc[hits.groupby(['sample', 'query']).bit_score.idxmax()].copy()
    mapping = pd.read_csv(DATA / 'TE_subject_families.csv')
    # Keep original mapping multiplicities and normalization rules.
    best = best.merge(mapping, left_on='subject', right_on='WBTransposonID', how='left', sort=False)
    family = best.TransposonFamily.fillna(best.subject).str.replace('Predicted_', '', regex=False)
    family = family.replace({'WBTransposon00000089': 'Tc4', 'WBTransposon00000090': 'Tc4',
                             'WBTransposon00000111': 'Tc7', 'WBTransposon00000112': 'Tc7',
                             'WBTransposon00000527': 'Tc8'})
    best['family'] = family.str.split('_').str[0].str.replace('Tc4v', 'Tc4', regex=False)
    best['family'] = best.family.str.replace('TC4', 'Tc4', regex=False).str.replace('TC5', 'Tc5', regex=False)
    return best[best.alignment_length.gt(100)].copy()


def count_table(events, samples, category, categories):
    """Report all retained biological lines, including zero-event lines."""
    counts = events.groupby(['sample', category]).size()
    grid = pd.MultiIndex.from_product([samples, categories], names=['sample', category])
    table = counts.reindex(grid, fill_value=0).rename('count').reset_index()
    table['strain'] = table['sample'].str.split('-F30-').str[0]
    return table


def plot_counts(table, category, categories, title, xlabel, filename, ymax, labels=None):
    """Boxplots and individual F30 lines, as in the paper."""
    sns.set_theme(style='ticks', context='paper', font_scale=1.0)
    fig, ax = plt.subplots(figsize=(max(4.0, len(categories) * .42), 3.5))
    sns.boxplot(data=table, x=category, y='count', hue='strain', order=categories,
                hue_order=STRAINS, palette={'WT': 'white', 'PY9248': 'white'},
                showfliers=False, linewidth=1, ax=ax)
    sns.swarmplot(data=table, x=category, y='count', hue='strain', order=categories,
                  hue_order=STRAINS, dodge=True, palette={'WT': '#0072B2', 'PY9248': '#E69F00'},
                  size=2.5, ax=ax)
    handles, _ = ax.get_legend_handles_labels()
    ax.legend(handles[-2:], ['Wild type (N2)', 'AFD triple mutant (PY9248)'],
              frameon=False, loc='lower center', bbox_to_anchor=(0.5, 1.005), fontsize=8, ncol=2)
    if labels:
        ax.set_xticks(range(len(categories)), labels)
    ax.set_ylabel('Count')
    ax.set_xlabel(xlabel)
    ax.set_title(title, pad=30)
    ax.set_ylim(-1, ymax)
    ax.tick_params(axis='x', labelrotation=90)
    sns.despine(ax=ax)
    fig.tight_layout()
    fig.savefig(OUT / filename)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--blast-reference', type=Path, help='Optionally rerun BLASTN using the WS279 TE FASTA')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(DATA / 'samples.csv')
    p0 = {r.strain: read_vcf(DATA / 'vcf' / f'{r.vcf_id}.vcf.gz')
          for r in meta[meta.generation.eq('P0')].itertuples()}
    f30 = meta[meta.generation.eq('F30')]
    variants = {r.sample: novel_variants(p0[r.strain], read_vcf(DATA / 'vcf' / f'{r.vcf_id}.vcf.gz'))
                for r in f30.itertuples()}
    samples = list(variants)
    for sample, v in variants.items():
        v.to_csv(OUT / f'{sample}_de_novo.csv', index=False)
    all_sv = pd.concat([v.assign(sample=s) for s, v in variants.items()], ignore_index=True)
    sv_tables = []
    for homozygous, kinds in SV_TYPES.items():
        table = count_table(all_sv[all_sv.Homozygous.eq(homozygous)], samples, 'Type', kinds)
        table['Homozygous'] = homozygous
        sv_tables.append(table)
        name = 'Homozygous' if homozygous else 'Heterozygous'
        plot_counts(table, 'Type', kinds, f'{name} SVs', 'SV Type', f'{name.lower()}_SVs.pdf',
                    50 if homozygous else 175, [SV_LABELS[k] for k in kinds])
    pd.concat(sv_tables, ignore_index=True).to_csv(OUT / 'SV_counts.csv', index=False)

    repeats = pd.read_csv(DATA / 'repeats_ce11.csv.gz')
    repeats.chromosome = repeats.chromosome.str.removeprefix('chr')
    repeat_lookup = {c: (x[['begin', 'end']].to_numpy(), x['class'].to_numpy())
                     for c, x in repeats.groupby('chromosome', sort=False)}
    breakends = pd.concat([annotate_breakends(v, repeat_lookup).assign(sample=s)
                          for s, v in variants.items()], ignore_index=True)
    breakends.to_csv(OUT / 'breakends.csv', index=False)
    # Published counts use the start boundary and a strict distance <10 bp.
    near = breakends[breakends.Repeat_Distance_Start.lt(10)].copy()
    near['repeat_class'] = near.Repeat_Class_Start.str.replace('TC4', 'Tc4', regex=False).str.replace('TC5', 'Tc5', regex=False)
    repeat_counts = count_table(near, samples, 'repeat_class', REPEAT_CLASSES)
    repeat_counts.to_csv(OUT / 'repeat_counts.csv', index=False)
    # The original pivot omitted lines without any qualifying event. Preserve
    # that plotting convention while retaining all zero-count lines in the CSV.
    repeat_plot = repeat_counts[repeat_counts['sample'].isin(near['sample'])]
    plot_counts(repeat_plot, 'repeat_class', REPEAT_CLASSES, 'Repeats nearby translocations',
                'Repeat Class', 'repeat_associated_breakends.pdf', 70)

    queries = {s: insertion_queries(v) for s, v in variants.items()}
    if args.blast_reference:
        hits = blast_insertions(queries, args.blast_reference.resolve())
    else:
        hits = pd.read_csv(DATA / 'insertion_blast_hits.tsv.gz', sep='\t')
    classified = classify_insertions(hits, queries)
    classified.to_csv(OUT / 'TE_insertion_hits.csv', index=False)
    te_counts = count_table(classified, samples, 'family', TE_FAMILIES)
    te_counts.to_csv(OUT / 'TE_insertion_counts.csv', index=False)
    # As in the original plot, show only lines with at least one retained hit.
    te_plot = te_counts[te_counts['sample'].isin(classified['sample'])]
    plot_counts(te_plot, 'family', TE_FAMILIES, 'TEs in homozygous insertions',
                'TE Family', 'TE_insertions.pdf', 50)
    print(f'{len(variants)} F30 lines; {len(all_sv)} de novo SVs; {len(breakends)} breakend records; '
          f'{len(classified)} qualifying TE insertion hits.')


if __name__ == '__main__':
    main()

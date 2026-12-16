"""RNA-seq and proteomics results accompanying the article."""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import pdist
from scipy.stats import pearsonr
from statsmodels.stats.multitest import multipletests

DATA = Path('data')
RESULTS = Path('results')
GSEA = RESULTS / 'gsea'
PUBLIC = DATA / 'public'
RESULTS.mkdir(exist_ok=True)
sns.set_theme(style='ticks', font_scale=0.8)

CONTRASTS = {
    'WT_HS_vs_WT': 'WT HS\nvs Ctrl',
    'PY9248_vs_WT': 'PY9248 Ctrl\nvs WT Ctrl',
    'PY9248_HS_vs_PY9248': 'PY9248 HS\nvs Ctrl',
    'PY9248_HS_vs_WT_HS': 'PY9248 HS\nvs WT HS',
    'AFD_SCA_vs_WT': 'AFD:SCA\nvs WT Ctrl',
    'AFD_HisCl1_histamine_vs_WT': 'AFD:HisCl1 Histamine\nvs WT Ctrl',
}
PUBLIC_LABELS = {
    'inx14': 'inx-14 RNAi vs WT',
    'PY9248_vs_WT': 'PY9248 vs WT',
    'emb4_vs_WT_ribo': 'emb-4(hc60) vs WT',
    'atfs1_et15': 'atfs-1(et15) vs WT',
    'hypox_vs_normox_WT_clean': 'Hypoxia vs Normoxia',
    'Pathogen_vs_WT': 'PA14 vs Control',
    'lin13': 'lin-13(n770) vs WT',
    'hsf1': 'hsf-1(sy441) vs WT',
    'flp6': 'flp-6(ok3056) vs WT',
    'pmk1': 'pmk-1(km25) vs WT',
}


def save(name):
    plt.tight_layout()
    plt.savefig(RESULTS / f'{name}.pdf', bbox_inches='tight')
    plt.close()


def significance(p):
    if pd.isna(p):
        return 'nd'
    if p < 0.001:
        return '***'
    if p < 0.01:
        return '**'
    if p < 0.05:
        return '*'
    return 'ns'


def study_contrasts():
    # Align the six original differential-expression tables by WormBase gene ID.
    # Use the PY9248 ordering of the archived combined plotting table.
    tables = {c: pd.read_csv(DATA / 'rnaseq' / f'{c}.csv', index_col='WormbaseID')
              for c in CONTRASTS}
    genes = tables['PY9248_vs_WT'].index
    for c, table in tables.items():
        if not table.index.is_unique or set(table.index) != set(genes):
            raise ValueError(f'Inconsistent gene IDs in {c}')
    return tables


tables = study_contrasts()
logfc = pd.DataFrame({c: tables[c].logFC.reindex(tables['PY9248_vs_WT'].index)
                      for c in CONTRASTS})
fdr = pd.DataFrame({c: tables[c].FDR.reindex(logfc.index) for c in CONTRASTS})
te = pd.read_csv(DATA / 'TE_annotation.csv', index_col='WormbaseID')
heatmap_genes = pd.read_csv(DATA / 'heatmap_genes.csv', index_col='WormbaseID')


def transposable_element_expression():
    # Mean logFC of all TE-associated genes; seaborn bootstrap 95% confidence intervals.
    values = logfc.loc[logfc.index.isin(te.index)]
    melted = values.melt(var_name='comparison', value_name='logFC')
    plt.figure(figsize=(3.1, 3.1))
    ax = sns.barplot(data=melted, x='comparison', y='logFC', color='grey',
                     order=list(CONTRASTS), errorbar=('ci', 95))
    ax.set_xticks(range(len(CONTRASTS)), list(CONTRASTS.values()), rotation=90)
    ax.set(xlabel='', ylabel='logFC of transposons')
    save('TE_expression')
    values.to_csv(RESULTS / 'TE_expression.csv')


def normalized_gene_expression():
    expression = pd.read_csv(DATA / 'normalized_expression.csv')
    groups = ['N2_Control', 'N2_HS', 'PY9248_Control', 'PY9248_HS']
    labels = ['WT Ctrl', 'WT HS', 'PY9248 Ctrl', 'PY9248 HS']
    palette = [sns.color_palette('colorblind')[i] for i in [1, 3, 5, 7]]
    for gene, name in [('WBGene00000518', 'ckk-1'), ('WBGene00017641', 'csr-1')]:
        data = expression.loc[expression.WormbaseID == gene]
        plt.figure(figsize=(2.7, 2.4))
        ax = sns.boxplot(data=data, x='Group', y='log_normalized_expression',
                         order=groups, hue='Group', hue_order=groups,
                         palette=palette, legend=False)
        ax.set_xticks(range(len(groups)), labels, rotation=35, ha='right')
        ax.set(title=name, xlabel='', ylabel='log normalized values')
        save(name)


def string_enrichment():
    # Genes significantly downregulated in all three pairwise comparisons.
    comparisons = ['WT_HS_vs_WT', 'PY9248_vs_WT', 'PY9248_HS_vs_PY9248']
    selected = (fdr[comparisons] < 0.05).all(axis=1) & (logfc[comparisons] < 0).all(axis=1)
    logfc.index[selected].to_series().to_csv(RESULTS / 'additively_downregulated_genes.txt',
                                             index=False, header=False)
    logfc.index.to_series().to_csv(RESULTS / 'STRING_background_genes.txt',
                                   index=False, header=False)
    # Plot the selected terms from the original STRING export.
    terms = pd.read_csv(DATA / 'STRING_enrichment.csv')
    terms['-log10(FDR)'] = -np.log10(terms['false discovery rate'])
    terms = terms.sort_values('-log10(FDR)', ascending=False)
    plt.figure(figsize=(3.6, 2.2))
    ax = sns.barplot(data=terms, x='-log10(FDR)', y='term description', color='grey')
    ax.axvline(-np.log10(0.05), color='black', linestyle='--')
    ax.set_ylabel('')
    save('STRING_enrichment')


def expression_heatmap(selection, comparisons, name):
    genes = heatmap_genes.loc[heatmap_genes[selection] == 1]
    values = logfc.loc[genes.index, comparisons].set_axis(genes.gene_name)
    adjusted = fdr.loc[genes.index, comparisons].set_axis(genes.gene_name)
    labels = adjusted.apply(lambda col: col.map(significance))
    plt.figure(figsize=(max(2.6, 0.85 * len(comparisons) + 1.0), max(2.5, len(genes) * 0.18)))
    ax = sns.heatmap(values, annot=labels, fmt='', cmap='vlag', center=0,
                     vmin=-2, vmax=2, cbar_kws={'label': 'logFC'}, yticklabels=True)
    ax.set_xticklabels([CONTRASTS[c] for c in comparisons], rotation=30, ha='right')
    ax.set(xlabel='', ylabel='')
    save(name)
    values.to_csv(RESULTS / f'{name}_logFC.csv')
    adjusted.to_csv(RESULTS / f'{name}_FDR.csv')


def omics_comparison():
    proteins = pd.read_csv(DATA / 'proteomics_PY9248_vs_WT.csv', index_col='WormbaseID')
    combined = proteins.add_suffix('_Proteomics').join(tables['PY9248_vs_WT'].add_suffix('_RNAseq'))
    # Only genes significant in both datasets enter the correlation and regression.
    return combined[(combined.FDR_Proteomics < 0.05) & (combined.FDR_RNAseq < 0.05)].copy()


def omics_correlation(atfs1=False):
    combined = omics_comparison()
    r, p = pearsonr(combined.logFC_RNAseq, combined.logFC_Proteomics)
    plt.figure(figsize=(2.8, 2.8))
    ax = sns.regplot(data=combined, x='logFC_RNAseq', y='logFC_Proteomics',
                     scatter_kws={'s': 5, 'color': 'grey'}, line_kws={'color': 'black'})
    ax.axhline(0, color='grey', linestyle='--')
    ax.axvline(0, color='grey', linestyle='--')
    bounds = combined[['logFC_RNAseq', 'logFC_Proteomics']]
    ax.set(xlim=(bounds.min().min(), bounds.max().max()),
           ylim=(bounds.min().min(), bounds.max().max()),
           xlabel='PY9248 vs WT (RNA-seq)', ylabel='PY9248 vs WT (proteomics)')
    ax.set_xticks([-5, -2.5, 0, 2.5, 5])
    ax.set_yticks([-5, -2.5, 0, 2.5, 5])
    if atfs1:
        # Original processed ATFS-1 table defines up/down by the sign of logFC.
        external = pd.read_csv(PUBLIC / 'atfs1_et15.csv').set_index('WormbaseID')
        combined['atfs1'] = None
        combined.loc[combined.index.isin(external.index[external.logFC < 0]), 'atfs1'] = 'Down'
        combined.loc[combined.index.isin(external.index[external.logFC > 0]), 'atfs1'] = 'Up'
        sns.scatterplot(data=combined, x='logFC_RNAseq', y='logFC_Proteomics', hue='atfs1',
                        hue_order=['Down', 'Up'], palette={'Down': '#3B4CC0', 'Up': '#C84E4E'}, ax=ax)
        save('ATFS1_omics_correlation')
    else:
        ax.text(0.03, 0.96, f'r = {r:.2f}\np = {p:.2e}', transform=ax.transAxes, va='top')
        for gene, name, dx, dy in [('WBGene00004094', 'ppw-2', 3, -1),
                                   ('WBGene00010263', 'wago-4', 3, -1),
                                   ('WBGene00011061', 'wago-1', 3, -0.5)]:
            x, y = combined.loc[gene, ['logFC_RNAseq', 'logFC_Proteomics']]
            ax.annotate(name, xy=(x, y), xytext=(x + dx, y + dy), fontsize=7,
                        arrowprops={'arrowstyle': '-|>', 'color': 'black', 'lw': 0.7})
        save('RNAseq_proteomics_correlation')
        combined.to_csv(RESULTS / 'RNAseq_proteomics_significant.csv')
        pd.DataFrame({'n': [len(combined)], 'Pearson_r': [r], 'Pvalue': [p]}).to_csv(
            RESULTS / 'RNAseq_proteomics_correlation.csv', index=False)


def neuropeptide_expression():
    genes = pd.read_csv(DATA / 'neuropeptides.csv', index_col='WormbaseID')
    data = tables['PY9248_vs_WT'].loc[lambda t: t.index.isin(genes.index)].join(genes)
    data['-log10(FDR)'] = -np.log10(data.FDR)
    data['Significant'] = 'No'
    data.loc[(data.FDR < 0.05) & (data.logFC < 0), 'Significant'] = 'Down'
    data.loc[(data.FDR < 0.05) & (data.logFC > 0), 'Significant'] = 'Up'
    plt.figure(figsize=(2.8, 2.8))
    ax = sns.scatterplot(data=data, x='logFC', y='-log10(FDR)', hue='Significant',
                         hue_order=['No', 'Down', 'Up'], legend=False,
                         palette={'No': '#bebebe', 'Down': '#3B4CC0', 'Up': '#C84E4E'})
    ax.axhline(-np.log10(0.05), color='black', linestyle='--')
    ax.axvline(0, color='black', linestyle='--')
    selected = [(g, data.loc[g, 'gene_name'], -1, -1) for g in data.nlargest(5, 'logFC').index]
    selected += [('WBGene00001449', 'flp-6', 1, -2), ('WBGene00013964', 'nlp-73', 1.5, -1.5)]
    for gene, name, dx, dy in selected:
        x, y = data.loc[gene, ['logFC', '-log10(FDR)']]
        ax.annotate(name, xy=(x, y), xytext=(x + dx, y + dy), fontsize=7,
                    arrowprops={'arrowstyle': '-|>', 'color': 'black', 'lw': 0.7})
    save('neuropeptides')
    data.to_csv(RESULTS / 'neuropeptides.csv')


def wormexp_enrichment():
    # Observed / expected overlap from the original WormExp export.
    data = pd.read_csv(DATA / 'WormExp_enrichment.csv')
    data['overlap'] = data.Counts / (data.ListSize * (data.PopHit / data['Pop Size']))
    data['signed_overlap'] = data.overlap * np.where(data.PY9248_direction == 'down', -1, 1)
    terms = ['Up by crh-1(tz2) mutant', 'Down by crh-1(tz2) mutant',
             'Up by pmk-1 (km25) (Bond)', 'Down by pmk-1 (km25) (Bond)',
             'Up in emb-4(hc60)', 'Down in emb-4(hc60)',
             'Up miR-243 mutant', 'Down miR-243 mutant',
             'Up in atfs-1(et15)', 'Down in atfs-1(et15)']
    data = data.set_index('Term').loc[terms]
    plt.figure(figsize=(4.8, 3.2))
    ax = plt.gca()
    y = np.arange(len(data))
    ax.barh(y, data.signed_overlap, color=np.where(data.signed_overlap < 0, '#3B4CC0', '#C84E4E'))
    ax.set_yticks(y, data.index)
    ax.invert_yaxis()
    ax.axvline(0, color='black', linestyle='--')
    for line in [1.5, 3.5, 5.5, 7.5]:
        ax.axhline(line, color='grey', linestyle='--')
    ax.set_xticks([-2, -1, 0, 1, 2], [2, 1, 0, 1, 2])
    ax.set_xlabel('Overlap (observed/expected)')
    for i, row in enumerate(data.itertuples()):
        ax.text(1.02, i, significance(row.Pvalue), transform=ax.get_yaxis_transform(), va='center', fontsize=7)
    save('WormExp_enrichment')
    data.to_csv(RESULTS / 'WormExp_enrichment.csv')


def te_family_expression():
    # Preserve the original annotation join, including repeated annotation entries.
    data = logfc.loc[logfc.index.isin(te.index)].join(te[['TransposonFamily']])
    medians = data.groupby('TransposonFamily')[list(CONTRASTS)].median()
    medians = medians.loc[medians.median(axis=1).sort_values(ascending=False).index]
    plt.figure(figsize=(5.3, 5.3))
    ax = sns.heatmap(medians, cmap='vlag', vmin=-5, vmax=5, yticklabels=True,
                     cbar_kws={'label': 'Median logFC'})
    ax.set_xticklabels(list(CONTRASTS.values()), rotation=45, ha='right')
    ax.set(xlabel='', ylabel='')
    save('TE_family_expression')
    medians.to_csv(RESULTS / 'TE_family_expression.csv')


def read_gsea(set_name, comparison):
    return pd.read_csv(GSEA / f'{set_name}_{comparison}.csv')


def gsea_summary(set_name, comparisons, labels, horizontal):
    data = pd.concat([read_gsea(set_name, c).assign(comparison=c) for c in comparisons], ignore_index=True)
    # Original Benjamini-Hochberg adjustment across the displayed comparisons.
    data['FDR_bh'] = multipletests(data.pval, method='fdr_bh')[1]
    data = data.sort_values('NES', ascending=horizontal)
    data['label'] = data.comparison.map(labels)
    plt.figure(figsize=(3.8, 3.3))
    if horizontal:
        ax = sns.barplot(data=data, y='label', x='NES', color='grey', errorbar=None)
        ax.axvline(0, color='black', linestyle='--')
        ax.set(xlabel='Normalized enrichment score', ylabel='', xlim=(-4, 4))
        for i, row in enumerate(data.itertuples()):
            ax.text(1.02, i, significance(row.FDR_bh), transform=ax.get_yaxis_transform(), va='center', fontsize=7)
    else:
        ax = sns.barplot(data=data, x='label', y='NES', color='grey', errorbar=None)
        ax.axhline(0, color='black', linestyle='--')
        ax.set(xlabel='', ylabel='Normalized enrichment score')
        ax.tick_params(axis='x', labelrotation=90)
        for i, row in enumerate(data.itertuples()):
            ax.text(i, row.NES + 0.08, significance(row.FDR_bh), ha='center', fontsize=7)
        ax.set_ylim(0, max(2.5, data.NES.max() + 0.35))
    save(f'{set_name}_GSEA_summary')
    data.to_csv(RESULTS / f'{set_name}_GSEA_summary.csv', index=False)


def ward_correlation(values):
    # Ward clustering on condensed correlation distances, as in the original analysis.
    return linkage(pdist(values, metric='correlation'), method='ward')


def te_family_enrichment():
    order = ['AFD_HisCl1_histamine_vs_WT', 'WT_HS_vs_WT', 'PY9248_HS_vs_WT_HS',
             'PY9248_HS_vs_PY9248', 'AFD_SCA_vs_WT', 'PY9248_vs_WT']
    nes = [read_gsea('TE_family', c).loc[lambda t: t['size'] > 4].set_index('pathway')['NES'].rename(c)
           for c in order]
    values = nes[0].to_frame().join(nes[1:])
    values = values.loc[values.median(axis=1).sort_values(ascending=False).index]
    ax = sns.clustermap(values, cmap='vlag', vmin=-2.5, vmax=2.5, row_cluster=False,
                        col_linkage=ward_correlation(values.T), figsize=(4.2, 3.4),
                        yticklabels=True, xticklabels=True)
    ax.ax_heatmap.set_xticklabels([CONTRASTS[c] for c in values.columns[ax.dendrogram_col.reordered_ind]],
                                  rotation=45, ha='right')
    ax.savefig(RESULTS / 'TE_family_GSEA.pdf', bbox_inches='tight')
    plt.close(ax.fig)
    values.to_csv(RESULTS / 'TE_family_GSEA_NES.csv')


def motif_enrichment():
    data = read_gsea('TF_motif', 'PY9248_vs_WT')
    data = data[data.padj < 0.05].sort_values('padj').iloc[:10].copy()
    data['-log10(padj)'] = -np.log10(data.padj)
    plt.figure(figsize=(3.2, 2.8))
    ax = sns.barplot(data=data, x='-log10(padj)', y='pathway', color='grey')
    ax.axvline(-np.log10(0.05), color='black', linestyle='--')
    ax.set_ylabel('')
    save('TF_motif_enrichment')
    data.to_csv(RESULTS / 'TF_motif_enrichment.csv', index=False)


def mutant_density(name, down, up):
    # Restrict to significant PY9248 DEGs and assign external regulation direction.
    data = tables['PY9248_vs_WT'].loc[lambda t: t.FDR < 0.05].copy()
    data['direction'] = None
    data.loc[data.index.isin(down), 'direction'] = 'Down'
    data.loc[data.index.isin(up), 'direction'] = 'Up'
    plt.figure(figsize=(2.8, 2.6))
    ax = sns.kdeplot(data=data.dropna(subset=['direction']), x='logFC', hue='direction',
                     fill=True, alpha=0.6, linewidth=2, hue_order=['Down', 'Up'],
                     palette={'Down': '#3B4CC0', 'Up': '#C84E4E'})
    ax.set(xlabel='PY9248 vs WT (logFC)', ylabel='Density', xlim=(-5, 5))
    save(f'{name}_density')


def wormexp_densities():
    mutants = pd.read_csv(PUBLIC / 'Mutants.txt', sep='\t', header=None)
    for name, down, up in [
        ('crh1', 'down by crh-1(tz2) mutant', 'UP by crh-1(tz2) mutant'),
        ('pmk1', 'down by pmk-1 (km25) (Bond)', 'UP by pmk-1 (km25) (Bond)'),
        ('mir243', 'Down miR-243 mutant', 'UP miR-243 mutant'),
    ]:
        mutant_density(name, mutants.loc[mutants[1] == down, 0], mutants.loc[mutants[1] == up, 0])


def external_density(name, filename):
    data = pd.read_csv(PUBLIC / filename)
    mutant_density(name, data.loc[data.logFC < 0, 'WormbaseID'], data.loc[data.logFC > 0, 'WormbaseID'])


def microarray_results(filename):
    # Original GEO2R probe-to-gene mapping and minimum-FDR probe selection.
    data = pd.read_csv(PUBLIC / filename, sep='\t', index_col=0)[['adj.P.Val', 'logFC']]
    mapping = pd.read_csv(PUBLIC / 'wormbaseID_genemap.csv', sep='\t', index_col=1)
    data = data.join(mapping[['WormBase Gene ID']]).dropna().drop_duplicates().reset_index(drop=True)
    data = data.loc[data.groupby('WormBase Gene ID')['adj.P.Val'].idxmin()]
    return data.set_index('WormBase Gene ID').rename(columns={'adj.P.Val': 'FDR'})[['logFC', 'FDR']]


def public_heatmap():
    # Preserve the original EMB-4 gene universe, left joins, and duplicate removal.
    data = pd.read_csv(PUBLIC / 'emb4_vs_WT_ribo.csv', index_col=0)[['logFC', 'FDR']].add_suffix('_emb4_vs_WT_ribo')
    atfs = pd.read_csv(PUBLIC / 'atfs1_et15.csv', index_col=0)[['logFC', 'FDR']]
    data = data.join(atfs.add_suffix('_atfs1_et15'))
    data = data.join(microarray_results('GSE53732.top.table_km25_vs_WT.tsv').add_suffix('_pmk1'))
    data = data.join(microarray_results('hypox_vs_normox_WT.csv').add_suffix('_hypox_vs_normox_WT_clean'))
    inx = pd.read_csv(PUBLIC / 'GSE216879_PROCESSED_DATA_FILES.txt.gz', sep='\t', index_col=0)
    inx = inx[['KD_OP50vsCT_OP50_log2FoldChange', 'KD_OP50vsCT_OP50_padj']]
    inx.columns = ['logFC_inx14', 'FDR_inx14']
    data = data.join(inx)
    for comparison, filename in [('lin13', 'lin13.csv'), ('Pathogen_vs_WT', 'Pathogen_vs_WT.csv'),
                                 ('hsf1', 'hsf1.csv')]:
        external = pd.read_csv(PUBLIC / filename, index_col=0)[['logFC', 'FDR']]
        data = data.join(external.add_suffix('_' + comparison))
    data = data.join(tables['PY9248_vs_WT'].add_suffix('_PY9248_vs_WT'))
    flp = pd.read_csv(PUBLIC / 'GSE68464_gene_result.csv', index_col=0)[['logFC']]
    flp['FDR'] = 1  # No replicate-level significance statistic in this table.
    data = data.join(flp.add_suffix('_flp6')).drop_duplicates()
    order = ['PY9248_vs_WT', 'hsf1', 'atfs1_et15', 'emb4_vs_WT_ribo', 'inx14', 'lin13',
             'pmk1', 'flp6', 'hypox_vs_normox_WT_clean', 'Pathogen_vs_WT']
    values = data.loc[heatmap_genes.index, ['logFC_' + c for c in order]]
    values.columns = order
    values = values.set_axis(heatmap_genes.gene_name).fillna(0)
    values = values.rename(columns=PUBLIC_LABELS)
    ax = sns.clustermap(values, cmap='vlag', center=0, vmin=-2, vmax=2, figsize=(6.5, 8),
                        row_linkage=ward_correlation(values), col_linkage=ward_correlation(values.T),
                        yticklabels=True, xticklabels=True)
    ax.savefig(RESULTS / 'public_data_heatmap.pdf', bbox_inches='tight')
    plt.close(ax.fig)
    values.to_csv(RESULTS / 'public_data_heatmap_logFC.csv')


# Execute all independent published analyses. Missing external inputs are reported;
# other errors are not suppressed. The exit status is nonzero if any analysis is incomplete.
if __name__ == '__main__':
    analyses = [
        ('TE expression', transposable_element_expression),
        ('Normalized gene expression', normalized_gene_expression),
        ('STRING enrichment', string_enrichment),
        ('sRNA pathway heatmap', lambda: expression_heatmap('sRNA_heatmap', ['PY9248_vs_WT'], 'sRNA_pathway')),
        ('RNA-seq/proteomics correlation', omics_correlation),
        ('AFD-dependent gene heatmap', lambda: expression_heatmap('AFD_heatmap', list(CONTRASTS)[:4], 'AFD_dependent_genes')),
        ('Neuropeptide expression', neuropeptide_expression),
        ('WormExp enrichment', wormexp_enrichment),
        ('TE family expression', te_family_expression),
        ('TE GSEA summary', lambda: gsea_summary('TE', list(CONTRASTS), CONTRASTS, False)),
        ('TE family GSEA', te_family_enrichment),
        ('TF motif enrichment', motif_enrichment),
        ('ATFS-1 omics correlation', lambda: omics_correlation(atfs1=True)),
        ('sRNA GSEA summary', lambda: gsea_summary('sRNA', list(PUBLIC_LABELS), PUBLIC_LABELS, True)),
        ('WormExp density plots', wormexp_densities),
        ('EMB-4 density', lambda: external_density('emb4', 'emb4_vs_WT_ribo_woDup_significant.csv')),
        ('ATFS-1 density', lambda: external_density('atfs1', 'atfs1_et15.csv')),
        ('Public-data heatmap', public_heatmap),
    ]
    missing = []
    for name, analysis in analyses:
        try:
            analysis()
        except FileNotFoundError as e:
            plt.close('all')
            missing.append(name)
            print(f'INCOMPLETE: {name}: {e.filename}', file=sys.stderr)
        else:
            print(f'OK: {name}')
    sys.exit(1 if missing else 0)

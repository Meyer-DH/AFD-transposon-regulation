"""Relative TE family abundance across natural C. elegans isotypes."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent
calls = pd.read_csv(ROOT / 'data' / '20231213_c_elegans_transposon_calls.bed.gz',
                    sep='\t', header=None, usecols=[3, 4], names=['Isotype', 'TE Family'])
counts = calls.groupby(['Isotype', 'TE Family']).size().rename('Count').reset_index()
counts['Isotype_Count'] = counts.groupby('Isotype').Count.transform('sum')
counts['TE_Perc'] = counts.Count / counts.Isotype_Count
outdir = ROOT / 'results'
outdir.mkdir(exist_ok=True)
counts.sort_values('TE_Perc', ascending=False).to_csv(outdir / 'CeNDR_TE_family_proportions.csv', index=False)
print(f'{counts.Isotype.nunique()} isotypes; {counts["TE Family"].nunique()} observed TE labels.')

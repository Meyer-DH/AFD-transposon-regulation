# Thermosensory neuron dysfunction alters transposable element regulation

Analysis code and input data for the RNA-seq, proteomics, whole-genome sequencing (WGS) and CeNDR results of the article.

## Run

From the repository root, with Python packages pandas, numpy, scipy, matplotlib, seaborn (>=0.13) and statsmodels, and R packages fgsea, ggplot2, tximport, edgeR and circlize:

```sh
Rscript GSEA.R
python Paper\_Code.py
```

`GSEA.R` calculates TE, TE-family, transcription-factor and sRNA enrichment. `Paper\_Code.py` generates the downstream panels and numerical results in `results/`. 

`RNAseq\_analysis.R` is the upstream differential-expression analysis, using transcript-length offsets, TMM normalization and batch-adjusted edgeR quasi-likelihood tests. It requires the Salmon files named in `data/samples.csv` in `data/salmon/`, and `data/tx2gene\_WS281.csv`. Run `Rscript RNAseq\_analysis.R` to regenerate the contrast tables and example-gene expression in `results/`. 

## WGS and CeNDR

```sh
python WGS\_analysis.py
Rscript plot\_circos.R
python cendr\_te.py
```

`WGS\_analysis.py` reproduces the de novo SV filtering, counts by SV type and zygosity, repeat-associated breakend counts, and TE insertion classification. It writes the variant records, both breakpoint annotations, count tables and plots to `results/wgs/`. `cendr\_te.py` calculates the observed family counts and proportions per natural isotype and writes `results/CeNDR\_TE\_family\_proportions.csv`.

The WGS inputs are:

* `data/wgs/vcf/`: 11 unfiltered pbsv VCFs. WGS reads: [PRJNA1190919](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1190919).
* `data/wgs/repeats\_ce11.csv.gz`: the repeat boundary annotations, from the UCSC ce11 `chromOut.tar.gz` resource ([UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/ce11/bigZips/)).
* `data/wgs/insertion\_blast\_hits.tsv.gz`: original BLASTN outfmt 6 hits for homozygous insertion queries. 
* `data/wgs/TE\_subject\_families.csv`: the WBTransposonID-to-family mapping from WormBase WS291 used to classify BLASTN hits.
* `data/20231213\_c\_elegans\_transposon\_calls.bed.gz`: original [Caenorhabditis Natural Diversity Resource](https://caendr.org/data/data-release/c-elegans/latest) TE calls (2023-12-13 release).

To regenerate the BLASTN alignments, install BLAST+ and supply the original WormBase WS279 reference `c\_elegans.PRJNA13758.WS279.transposons.fa`:

```sh
python WGS\_analysis.py --blast-reference /path/to/c\_elegans.PRJNA13758.WS279.transposons.fa
```

## Included inputs: RNA-seq and proteomics

* `data/rnaseq/`: six contrasts (WormBase gene ID, logFC, FDR).
* `data/samples.csv`: 43 RNA-seq samples used to fit the original edgeR model.
* `data/normalized\_expression.csv`: normalized expression of ckk-1 and csr-1 in the four plotted groups.
* `data/proteomics\_PY9248\_vs\_WT.csv`: gene IDs, logFC and FDR for the proteomics comparison.
* `data/TE\_annotation.csv`: WormBase WS291 TE IDs and families.
* `data/heatmap\_genes.csv`, `data/neuropeptides.csv`, `data/sRNA\_gene\_set.csv`, `data/TF\_motif\_gene\_sets.csv`: curated gene lists.
* `data/STRING\_enrichment.csv`, `data/WormExp\_enrichment.csv`: selected rows and statistics from the original external enrichment exports. Full exports are reported in the article's supplementary tables.

GN112 is AFD:SCA; lnBFF96 is the original group label for AFD:HisCl1 (BJS1062).

## External inputs not included

RNA-seq: [GSE282988](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282988). Proteomics: [PXD056414](https://www.ebi.ac.uk/pride/archive/projects/PXD056414). Upstream preprocessing and sample exclusions are described in the article.

For public-data comparisons, supply the original processed files below under `data/public/`.

|File|Source|
|-|-|
|`Mutants.txt`|WormExp|
|`atfs1\_et15.csv`|GSE110984|
|`emb4\_vs\_WT\_ribo.csv`, `emb4\_vs\_WT\_ribo\_woDup\_significant.csv`|GSE94455|
|`GSE53732.top.table\_km25\_vs\_WT.tsv`|GSE53732, GEO2R|
|`hypox\_vs\_normox\_WT.csv`|GSE228851, GEO2R|
|`wormbaseID\_genemap.csv`|Microarray probe-to-WormBase mapping|
|`GSE216879\_PROCESSED\_DATA\_FILES.txt.gz`|GSE216879|
|`lin13.csv`|GSE87523|
|`Pathogen\_vs\_WT.csv`|GSE122544|
|`hsf1.csv`|GSE241011|
|`GSE68464\_gene\_result.csv`|GSE68464|




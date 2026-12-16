# Gene-level RNA-seq quantification and batch-adjusted differential expression.
library(tximport)
library(edgeR)

samples = read.csv('data/samples.csv')
files = file.path('data/salmon', samples$File)
tx2gene = read.csv('data/tx2gene_WS281.csv')
txi = tximport(files, type='salmon', tx2gene=tx2gene)
colnames(txi$abundance) = samples$Group
colnames(txi$counts) = samples$Group
colnames(txi$length) = samples$Group

# TMM normalization with transcript-length offsets and expression filtering.
cts.g = txi$counts
normMat = txi$length
normMat = normMat / exp(rowMeans(log(normMat)))
o = log(calcNormFactors(cts.g/normMat)) + log(colSums(cts.g/normMat))
y = DGEList(cts.g, group=samples$Group)
y = scaleOffset(y, t(t(log(normMat)) + o))
y = y[filterByExpr(y, group=samples$GroupBatch), ]

# All retained samples enter the batch-adjusted model.
Group = samples$Group
Batch = samples$Batch
design = model.matrix(~0+Group+Batch)
colnames(design) = sub('Group', '', colnames(design))
y = estimateDisp(y, design)
fit = glmQLFit(y, design)

# Only contrasts used in the paper.
contrasts = makeContrasts(
    WT_HS_vs_WT = N2_HS - N2_Control,
    PY9248_vs_WT = PY9248_Control - N2_Control,
    PY9248_HS_vs_PY9248 = PY9248_HS - PY9248_Control,
    PY9248_HS_vs_WT_HS = PY9248_HS - N2_HS,
    AFD_SCA_vs_WT = GN112_Control - N2_Control,
    AFD_HisCl1_histamine_vs_WT = lnBFF96_Histamin - N2_Control,
    levels=design)

dir.create('results/rnaseq', recursive=TRUE, showWarnings=FALSE)
for (comparison in colnames(contrasts)) {
    test = glmQLFTest(fit, contrast=contrasts[, comparison])
    tt = topTags(test, n=nrow(y), sort.by='logFC', adjust.method='BH')[[1]]
    write.csv(data.frame(WormbaseID=rownames(tt), logFC=tt$logFC, FDR=tt$FDR),
              file.path('results/rnaseq', paste0(comparison, '.csv')), row.names=FALSE)
}

# Log-normalized expression for the two example genes and displayed groups.
logTMM = cpm(y, log=TRUE)
keep = samples$Group %in% c('N2_Control', 'N2_HS', 'PY9248_Control', 'PY9248_HS')
expression = do.call(rbind, lapply(c('WBGene00000518', 'WBGene00017641'), function(gene) {
    data.frame(WormbaseID=gene, Sample=samples$File[keep], Group=samples$Group[keep],
               log_normalized_expression=as.numeric(logTMM[gene, keep]))
}))
write.csv(expression, 'results/normalized_expression.csv', row.names=FALSE)

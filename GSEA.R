# Ranked gene set enrichment for TE genes, TE families, TF motifs and sRNA genes.
library(fgsea)
library(ggplot2)

outdir = 'results/gsea'
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

# Original gene-set definitions. The TE and TE-family sets are taken from the
# same WS291 annotation, preserving all entries and their order.
te = read.csv('data/TE_annotation.csv')
te_set = list(TE=te$WormbaseID)
te_families = split(te$WormbaseID, te$TransposonFamily)
read_gene_sets = function(file) {
    sets = read.csv(file)
    split(sets$Genes, sets$ID)
}
motifs = read_gene_sets('data/TF_motif_gene_sets.csv')
srna = read_gene_sets('data/sRNA_gene_set.csv')

# Running enrichment score, using the original fgsea plot calculation.
plot_enrichment = function(pathway, stats, result) {
    ord = order(rank(-stats))
    statsAdj = stats[ord]
    statsAdj = sign(statsAdj) * abs(statsAdj)
    statsAdj = statsAdj / max(abs(statsAdj))
    pathway = sort(unname(as.vector(na.omit(match(pathway, names(statsAdj))))))
    gseaRes = calcGseaStat(statsAdj, selectedStats=pathway, returnAllExtremes=TRUE)
    bottoms = gseaRes$bottoms
    tops = gseaRes$tops
    n = length(statsAdj)
    xs = as.vector(rbind(pathway - 1, pathway))
    ys = as.vector(rbind(bottoms, tops))
    toPlot = data.frame(x=c(0, xs, n+1), y=c(0, ys, 0))
    diff = (max(tops) - min(bottoms)) / 8
    ggplot(toPlot, aes(x=x, y=y)) +
        geom_point(color='green', size=0.1) + geom_line(color='green') +
        geom_hline(yintercept=c(max(tops), min(bottoms)), colour='red', linetype='dashed') +
        geom_hline(yintercept=0, colour='black') + geom_vline(xintercept=which(stats < 0)[1]) +
        geom_segment(data=data.frame(x=pathway), aes(x=x, y=-diff/2, xend=x, yend=diff/2),
                     linewidth=0.2) +
        theme_bw() + theme(panel.border=element_blank(), panel.grid.minor=element_blank()) +
        labs(x='Gene rank', y='Enrichment score',
             subtitle=paste0('NES: ', round(result$NES, 2), '; FDR: ', format(result$padj, digits=3)))
}

run_gsea = function(file, comparison, set_name, pathways, nPerm, curves=FALSE) {
    dat = read.csv(file)
    stats = as.numeric(dat$logFC)
    names(stats) = as.character(dat$WormbaseID)
    stats = sort(stats, decreasing=TRUE)
    result = as.data.frame(fgseaMultilevel(pathways, stats, nPermSimple=nPerm, minSize=5))
    result = result[order(result$padj), ]
    prefix = file.path(outdir, paste(set_name, comparison, sep='_'))
    write.csv(result[, c('pathway', 'pval', 'padj', 'log2err', 'ES', 'NES', 'size')],
              paste0(prefix, '.csv'), row.names=FALSE)
    if (curves) {
        for (i in seq_len(nrow(result))) {
            name = result$pathway[i]
            ggsave(paste0(prefix, '_', name, '.pdf'),
                   plot=plot_enrichment(pathways[[name]], stats, result[i, ]), width=3, height=2.6)
        }
    }
}

comparisons = c('WT_HS_vs_WT', 'PY9248_vs_WT', 'PY9248_HS_vs_PY9248',
                'PY9248_HS_vs_WT_HS', 'AFD_SCA_vs_WT', 'AFD_HisCl1_histamine_vs_WT')
for (comparison in comparisons) {
    file = file.path('data/rnaseq', paste0(comparison, '.csv'))
    run_gsea(file, comparison, 'TE', te_set, 1000, curves=TRUE)
    run_gsea(file, comparison, 'TE_family', te_families, 10000)
}
file = 'data/rnaseq/PY9248_vs_WT.csv'
run_gsea(file, 'PY9248_vs_WT', 'TF_motif', motifs, 1000)
run_gsea(file, 'PY9248_vs_WT', 'sRNA', srna, 1000, curves=TRUE)

# The nine published external comparisons require their original ranked tables.
comparisons = c('atfs1_et15', 'emb4_vs_WT_ribo', 'flp6', 'hsf1',
                'hypox_vs_normox_WT_clean', 'inx14', 'lin13', 'Pathogen_vs_WT', 'pmk1')
missing = character()
for (comparison in comparisons) {
    file = file.path('data/public/ranked', paste0(comparison, '.csv'))
    if (!file.exists(file)) {
        missing = c(missing, file)
    } else {
        run_gsea(file, comparison, 'sRNA', srna, 1000, curves=TRUE)
    }
}
if (length(missing)) {
    message('Missing public-data rankings:\n', paste(missing, collapse='\n'))
    quit(status=1)
}

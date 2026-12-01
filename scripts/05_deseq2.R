# =============================================================================
# Step 5: differential expression with DESeq2 (based on Lab 06, DESeq_STAR.R)
# A. thaliana Col-0, cold 3 h vs control 0 h (PRJNA815365), 3 replicates each
# Usage in RStudio Server (Open OnDemand) with:
#   source("/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/scripts/05_deseq2.R", echo = TRUE)
# =============================================================================

.libPaths(c("/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/R"))

library(tidyverse)
library(pheatmap)
library(DESeq2)
library(EnhancedVolcano)

setwd("/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq")
out_dir <- "results/05_deseq2"


#################################
# 1. Load counts and metadata ###
################################# 
fc <- read.table("results/04_counts/gene_counts.txt", header = TRUE, row.names = 1,
                 comment.char = "#", check.names = FALSE)

# keep the sample columns only (the first 5 columns are Chr, Start, End, Strand, Length)
count_matrix <- fc[, 6:ncol(fc)]

# clean the column names: Col_0h_rep1.Aligned.sortedByCoord.out.bam -> Col_0h_rep1
colnames(count_matrix) <- gsub(".Aligned.sortedByCoord.out.bam", "", colnames(count_matrix), fixed = TRUE)

# load up the metadata
samples <- read_csv("/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/star_data.csv")

samples <- samples[samples$sample_id %in% colnames(count_matrix), ]
samples$treatment <- factor(samples$treatment)
samples$time      <- factor(samples$time)
samples$replicate <- factor(samples$replicate)

# same sample order in the count matrix and in the metadata
count_matrix <- count_matrix[, samples$sample_id]


#################
# 2. Run DESeq2 #
#################
dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = samples, design = ~ time)
dds <- DESeq(dds)
saveRDS(dds, file.path(out_dir, "dds.rds"))

# dispersion estimates
png(file.path(out_dir, "dispersion_plot.png"), width = 7, height = 5, units = "in", res = 300)
plotDispEsts(dds)
dev.off()


####################
# 3. Results table #
####################
res <- results(dds)

head(res)
summary(res)

# order the results by smallest padj, then largest absolute log change
res_ord <- res[order(res$padj, -abs(res$log2FoldChange)),]

# save the file
write.csv(res_ord, file = file.path(out_dir, "star_featurecounts_results.csv"))

# get a list of the groupings
resultsNames(dds)

# filter the file to padj level
res_sig <- as.data.frame(res[which(res$padj < 0.05),])

# sort based on log2fold values
res_sig <- res_sig[order(res_sig$padj, -abs(res_sig$log2FoldChange)),]

# write the significant results to file
write.csv(res_sig, file = file.path(out_dir, "star_featurecounts_sig_results.csv"))


##########################################################
# 4. Sample-level plots: PCA and sample-distance heatmap #
##########################################################
# variance-stabilizing transformation 
vsd <- vst(dds)

# PCA of the 500 most variable genes, colored by time point
p_pca <- plotPCA(vsd, intgroup = "time") +
  geom_text(aes(label = name), vjust = -1, size = 3) +
  theme_bw()
ggsave(file.path(out_dir, "pca_plot.png"), p_pca, width = 7, height = 5, dpi = 300)
write.csv(plotPCA(vsd, intgroup = "time", returnData = TRUE), file.path(out_dir, "pca_coordinates.csv"), row.names = FALSE)

# Euclidean distances between samples, clustered
sample_dists <- dist(t(assay(vsd)))
pheatmap(as.matrix(sample_dists),
         clustering_distance_rows = sample_dists,
         clustering_distance_cols = sample_dists,
         filename = file.path(out_dir, "sample_distance_heatmap.png"), width = 6, height = 5)


#################################################
# 5. Gene-level plots: MA plot and volcano plot #
#################################################
# create a contrast with alpha cutoff (first list item is condition from samples object)
res_time1 <- results(dds, alpha = 0.05, contrast = c("time", "3h", "0h"))

png(file.path(out_dir, "ma_plot1.png"), width = 7, height = 5, units = "in", res = 300)
plotMA(res_time1, ylim = c(-12, 12), main = "Cold 3 h vs control 0 h")
dev.off()

# now create a contrast in the opposite direction
res_time2 <- results(dds, alpha = 0.05, contrast = c("time", "0h", "3h"))

# does the MA plot look identical?
png(file.path(out_dir, "ma_plot2.png"), width = 7, height = 5, units = "in", res = 300)
plotMA(res_time2, ylim = c(-12, 12), main = "Cold 0 h vs control 3 h")
dev.off()

# make a volcano plot
p_volcano <- EnhancedVolcano(res, x = 'log2FoldChange',
                             lab = row.names(res),
                             pCutoff = 1e-100,
                             FCcutoff = 2,
                             y = 'padj')
ggsave(file.path(out_dir, "volcano_plot.png"), p_volcano, width = 10, height = 8, dpi = 300)


#######################################
# 6. Single gene and top 20 genes     #
#######################################
# create a plot for a single gene using the normalized counts
png(file.path(out_dir, "plotcounts_AT4G25480.png"), width = 6, height = 5, units = "in", res = 300)
plotCounts(dds, gene = "gene-AT4G25480", intgroup = "time")
dev.off()

# create a heatmap using the vst object from above (top 20 genes based on log2foldChange)
mat <- assay(vsd)[ head(order(-abs(res$log2FoldChange)), 20), ]
mat <- mat - rowMeans(mat) 
mat <- data.frame(mat)

pheatmap(mat, cluster_rows = TRUE, show_rownames = TRUE,
         cluster_cols = TRUE,
         filename = file.path(out_dir, "heatmap_top20.png"), width = 6, height = 6)
# =============================================================================
# EPP622 (2026) - Test 4, Option 1: RNA-Seq
# Step 6 ("one step past"): GO and KEGG enrichment of the DE gene set
# GSEA (gseGO, gseKEGG) and over-representation (enrichKEGG), as in Lab 07
# Run in RStudio Server (Open OnDemand) with:
#   source("/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/scripts/06_enrichment.R", echo = TRUE)
# =============================================================================

# Pre-installed course R packages (same line as Lab 07)
.libPaths(c("/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/R"))

library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(pathview)
library(DOSE)
library(gage)
library(pathview)
library("org.At.tair.db", character.only = TRUE); keytypes(org.At.tair.db)


setwd("/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/results/05_deseq2")
out_dir <- "/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/results/06_enrichment"


############################ 
# 1. Gene sets from Step 5 #
############################
df = read.csv("star_featurecounts_results.csv", header=TRUE)

# rename to "gene"
names(df)[names(df) == "X"] <- "gene"

# make a new gene names column ("Name") by stripping off the "gene-" prefix using gsub function
df$Name <- sub("^gene-", "", df$gene)

# manually make a list of the log2fold change values only
l2f_gene_list <- df$log2FoldChange
length(l2f_gene_list)

# make this a named list by adding the Name column
names(l2f_gene_list) <- df$Name

# remove any missing genes from our list
gene_list<-na.omit(l2f_gene_list)
length(l2f_gene_list)

# sort the list from greatest to least log2fold change values
gene_list = sort(gene_list, decreasing = TRUE)


#################################################################
# 2. GO enrichment: BP, CC and MF together (ont = "ALL") #
#################################################################
gsea <- gseGO(geneList=gene_list, 
              ont ="ALL", 
              keyType = "TAIR",  
              minGSSize = 10, 
              maxGSSize = 1000, 
              pvalueCutoff = 0.01, 
              verbose = TRUE, 
              OrgDb = org.At.tair.db,
              pAdjustMethod = "BH")

write.csv(as.data.frame(gsea), file.path(out_dir, "gseGO_results.csv"), row.names = FALSE)

p_gsea_dot <- dotplot(gsea, showCategory=10, split=".sign") + facet_grid(.~.sign)
p_gsea_dot
ggsave(file.path(out_dir, "gseGO_dotplot.png"), p_gsea_dot, width = 10, height = 8, dpi = 300)

# optional, but useful, plots
p_ridge <- ridgeplot(gsea) + labs(x = "enrichment distribution")
p_ridge
ggsave(file.path(out_dir, "gseGO_ridgeplot.png"), p_ridge, width = 10, height = 8, dpi = 300)

for (i in 1:5) {
  p <- gseaplot(gsea, by = "all", title = gsea$Description[i], geneSetID = i)
  print(p)
  ggsave(file.path(out_dir, paste0("gseaplot_", i, ".png")), p, width = 8, height = 6, dpi = 300)

}

# grab a few terms and pull any relevant literature to show trends in findings
# terms <- gsea$Description[1:4]
# pmcplot(terms, 2010:2026, proportion=FALSE)


#################
# gage approach #
#################
# for many organisms, we won't be lucky enough to have a TAIR dedicated GO database
# the gage database works for some species (supply the shorthand name below)

# kg.ath <- kegg.gsets(species="ath")
# kegg_df = kg.ath[["kg.sets"]]
# unique_entries <- unique(unlist(kegg_df))
# binary_matrix <- sapply(kegg_df, function(x) as.integer(unique_entries %in% x))
# result_df <- as.data.frame(binary_matrix, row.names = unique_entries)
# colnames(result_df) <- names(kegg_df)
# result_df <- tibble::rownames_to_column(result_df, var = "Name")
# merged_df <- merge(df, result_df, by="Name", all.x=TRUE)


################################################################################
# 3. KEGG pathways (organism "ath"; KEGG uses the AGI codes as gene IDs)
################################################################################
kegg_species <- clusterProfiler:::kegg_species_data()
ath <- search_kegg_organism("ath", by='kegg_code')

# over-representation test (only uses gene names)
res_sig = subset(df, abs(df$log2FoldChange) > 2)
res_sig = subset(res_sig, res_sig$padj < 0.05)
gene <- res_sig$Name
write.csv(res_sig, file.path(out_dir, "kegg_input_DEGs.csv"), row.names = FALSE)
length(gene)
"AT4G25480" %in% gene

kk <- enrichKEGG(gene,
                 organism="ath",
                 pvalueCutoff=0.05,
                 pAdjustMethod="BH")
head(kk)
write.csv(as.data.frame(kk), file.path(out_dir, "kegg_ora_results.csv"), row.names = FALSE)


# green means the gene is in "ath" set, and red means it is in our enriched set
browseKEGG(kk, 'ath04075')
browseKEGG(kk, 'ath04626')

# gseKEGG gene set enrichment analysis (gsea) (takes in log2FC with gene names)
kk2 <- gseKEGG(geneList      = gene_list,
               organism      = "ath",
               pvalueCutoff  = 0.05,
               verbose       = FALSE,
               pAdjustMethod = "fdr")

summary(as.data.frame(kk2))
write.csv(as.data.frame(kk2), file.path(out_dir, "gseKEGG_results.csv"), row.names = FALSE)

p_kk2_dot <- dotplot(kk2, showCategory=10, split=".sign") + facet_grid(.~.sign)
p_kk2_dot
ggsave(file.path(out_dir, "gseKEGG_dotplot.png"), p_kk2_dot, width = 10, height = 8, dpi = 300)


korg <- cbind("ktax.id" = "T00041", "tax.id" = "3702", "kegg.code" = "ath",
              "scientific.name" = "Arabidopsis thaliana", "common.name" = "thale cress",
              "entrez.gnodes" = "1", "kegg.geneid" = "816394", "ncbi.geneid" = "816394",
              "ncbi.proteinid" = "NP_001325249.1 ", "uniprot" = "A0A178VXX1")

# pathview saves its images in the working directory
setwd(out_dir)
pathview(gene.data  = gene_list,
         pathway.id = "ath04075",
         species    = "ath")
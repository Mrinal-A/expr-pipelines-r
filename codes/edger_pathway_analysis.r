
# ---- Install packages (only once) ----
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c("edgeR", "clusterProfiler", "org.Hs.eg.db", "ReactomePA"))
install.packages(c("ggplot2", "dplyr", "stringr"))

# ---- Load packages ----
library(edgeR)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(ggplot2)
library(dplyr)

# ---- Set working directory ----
setwd("path/to/exam/folder")      # change this
getwd()


# =====================  edgeR  =====================

# Read the raw count matrix (genes = rows, samples = columns)
counts <- read.csv("counts.csv", row.names = 1)      # change file name
# For a tab-separated file use:
# counts <- read.delim("counts.txt", row.names = 1)

head(counts)
dim(counts)
colnames(counts)

# Define sample groups (CHANGE to match your samples, in column order)
group <- factor(c("control", "control", "control",
                  "treated", "treated", "treated"))

# Create DGEList object
y <- DGEList(counts = counts, group = group)

# Filter lowly expressed genes
keep <- filterByExpr(y)
y <- y[keep, , keep.lib.sizes = FALSE]

# TMM normalization
y <- calcNormFactors(y)

# Design matrix
design <- model.matrix(~ group)

# Estimate dispersion
y <- estimateDisp(y, design)

# Fit quasi-likelihood model and test
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = 2)

# All results with Benjamini-Hochberg adjusted p-value (FDR)
res <- topTags(qlf, n = Inf, adjust.method = "BH")$table
head(res)

# Differentially expressed genes: FDR <= 0.05 and |logFC| >= 2
deg <- res[res$FDR <= 0.05 & abs(res$logFC) >= 2, ]

# NUMBER OF DEGs  (this is the answer to "how many genes")
nrow(deg)

# Up and down regulated
sum(deg$logFC >= 2)     # upregulated
sum(deg$logFC <= -2)    # downregulated

# Save the DEG list
write.csv(deg, "DEG_list.csv")

# ---- If the data has NO replicates (one sample per group) ----
# edgeR cannot estimate dispersion. Use a fixed value instead:
#   y <- DGEList(counts = counts, group = group)
#   y <- calcNormFactors(y)
#   et <- exactTest(y, dispersion = 0.1)
#   res <- topTags(et, n = Inf, adjust.method = "BH")$table


# ===================== Pathway analysis  =====================

# Gene IDs: if row names are gene SYMBOLS, convert to Entrez IDs
deg_genes <- rownames(deg)

gene_df <- bitr(deg_genes,
                fromType = "SYMBOL",
                toType   = "ENTREZID",
                OrgDb    = org.Hs.eg.db)

# If row names are ENSEMBL IDs, use instead:
# gene_df <- bitr(deg_genes, fromType = "ENSEMBL",
#                 toType = "ENTREZID", OrgDb = org.Hs.eg.db)

deg_entrez <- gene_df$ENTREZID

# Background (universe) = all genes tested
univ_df <- bitr(rownames(res),
                fromType = "SYMBOL",
                toType   = "ENTREZID",
                OrgDb    = org.Hs.eg.db)

# Reactome pathway enrichment
reactome_ego <- enrichPathway(
  gene          = deg_entrez,
  universe      = univ_df$ENTREZID,
  organism      = "human",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  readable      = TRUE
)

head(reactome_ego)

# Convert to data frame and take the TOP 5 pathways (lowest adj. p-value)
reactome_df  <- as.data.frame(reactome_ego)
reactome_top <- reactome_df %>%
  slice_min(order_by = p.adjust, n = 5, with_ties = FALSE)

# REPORT the top 5 pathways
reactome_top[, c("Description", "Count", "p.adjust")]

# Wrap long names
reactome_top$Description <- stringr::str_wrap(reactome_top$Description, width = 40)

# Bar plot
p_pathway <- ggplot(
  reactome_top,
  aes(x = Count,
      y = reorder(Description, Count),
      fill = p.adjust)
) +
  geom_bar(stat = "identity") +
  scale_fill_viridis_c(direction = -1) +
  theme_minimal() +
  labs(
    title = "Top 5 Enriched Reactome Pathways",
    x = "Gene Count",
    y = NULL,
    fill = "Adjusted p-val"
  ) +
  theme(
    axis.text.y = element_text(size = 9, face = "bold"),
    plot.title  = element_text(face = "bold", hjust = 0.5)
  )

print(p_pathway)

# SAVE the bar plot
ggsave("top5_pathways_barplot.png",
       plot = p_pathway, width = 9, height = 5, dpi = 300)

# ---- Alternative: KEGG instead of Reactome ----
# kegg <- enrichKEGG(gene = deg_entrez, organism = "hsa", pvalueCutoff = 0.05)
# head(as.data.frame(kegg), 5)
# barplot(kegg, showCategory = 5)

# ---- Alternative: GO instead of Reactome ----
# ego <- enrichGO(gene = deg_entrez, OrgDb = org.Hs.eg.db, ont = "BP",
#                 pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE)
# barplot(ego, showCategory = 5)


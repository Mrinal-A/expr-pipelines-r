BiocManager::install(c("airway", "DESeq2", "clusterProfiler", "org.Hs.eg.db"), lib = Sys.getenv("R_LIBS_USER"))

library(airway)
library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)

# Load data object
data(airway)

# Set up the DESeq dataset (comparing treated vs untreated)
dds <- DESeqDataSetFromMatrix(countData = assay(airway),
                              colData = colData(airway),
                              design = ~ cell + dex)

# Run the differential expression analysis pipeline
dds <- DESeq(dds)

# Extract the results (dexamethasone treated vs untreated)
res <- results(dds)

# Convert DESeq results to a data frame
res_df <- as.data.frame(res)
res_df$Ensembl <- rownames(res_df)

# Map Ensembl IDs to Gene Symbols using AnnotationDbi
symbols <- mapIds(org.Hs.eg.db,
                  keys = res_df$Ensembl,
                  column = "SYMBOL",
                  keytype = "ENSEMBL",
                  multiVals = "first")

res_df$SYMBOL <- symbols

# Clean up: remove rows with missing symbols or NA stats
res_df <- res_df[!is.na(res_df$SYMBOL) & !is.na(res_df$stat), ]

# Create a named vector using the Wald statistic (or log2FoldChange)
geneList <- res_df$stat
names(geneList) <- res_df$SYMBOL

# Sort descending and remove duplicates
geneList <- sort(geneList[!duplicated(names(geneList))], decreasing = TRUE)

# Run Gene Ontology GSEA
airway_gsea <- gseGO(geneList     = geneList,
                     OrgDb        = org.Hs.eg.db,
                     keyType      = "SYMBOL",
                     ont          = "BP",
                     pvalueCutoff = 0.05,
                     nPermSimple  = 10000,
                     verbose      = FALSE)

# Check top pathways
head(airway_gsea)
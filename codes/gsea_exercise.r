#Exercise : perform GSEA on a given dataset
library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)

# 1. Read your specific CSV file
my_data <- read.csv("gsea_exercise_genelist.csv", header = TRUE)

# 2. Check the column names so you know which ones to use below
head(my_data)

# Extract values and assign gene identifiers as names
geneList <- my_data$logFC  
names(geneList) <- my_data$gene_symbol

# Remove any missing values
geneList <- na.omit(geneList)

# Sort in descending order (highest score/fold-change to lowest)
geneList <- sort(geneList, decreasing = TRUE)

# Verify it worked (should look like a named vector)
head(geneList)

# 1. Clean your geneList to remove duplicates and break exact ties
geneList <- geneList[!duplicated(names(geneList))]

set.seed(42) # Ensures reproducibility
geneList <- geneList + rnorm(length(geneList), mean = 0, sd = 1e-10)

# Re-sort in descending order
geneList <- sort(geneList, decreasing = TRUE)

# 2. Run gseGO with the increased permutation depth and keyType
ego_gsea <- gseGO(geneList     = geneList,
                  OrgDb        = org.Hs.eg.db,
                  keyType      = "SYMBOL",
                  ont          = "BP",
                  pvalueCutoff = 0.05,
                  nPermSimple  = 10000,  # <-- Fixes the NA p-value warnings
                  verbose      = FALSE)

# 3. Verify your results
head(ego_gsea)

#Visualisation using ggplot2 and Ridgeplot
library(ggplot2)
library(ridgeplot)

# --- 1. Dotplot ---
p1 <- dotplot(ego_gsea, showCategory = 10, split = ".sign") + 
  facet_wrap(~.sign, scales = "free")

print(p1) # Display in RStudio

ggsave(filename = "gsea_dotplot.png", 
       plot = p1, 
       width = 10, 
       height = 7, 
       dpi = 300)

# --- 2. Ridgeplot ---
p2 <- ridgeplot(ego_gsea, showCategory = 10)

print(p2) # Display in RStudio

ggsave(filename = "gsea_ridgeplot.png", 
       plot = p2, 
       width = 10, 
       height = 7, 
       dpi = 300)
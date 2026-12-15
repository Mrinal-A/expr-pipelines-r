#Pathway analysis using ReactomePA
BiocManager::install("ReactomePA", lib = Sys.getenv("R_LIBS_USER"))

# Load the library
library(ReactomePA)

# Run Reactome pathway enrichment analysis
reactome_ego <- enrichPathway(gene          = gene,
                              universe      = names(geneList),
                              organism      = "human", # use "human" for org.Hs.eg.db
                              pAdjustMethod = "BH",
                              pvalueCutoff  = 0.05,
                              readable      = TRUE)    # converts Entrez IDs back to gene symbols

# View the top results
head(reactome_ego)

library(ggplot2)
library(dplyr)

# Convert results to a data frame and filter for the top 10 pathways
reactome_df <- as.data.frame(reactome_ego)

reactome_top <- reactome_df %>%
  slice_max(order_by = Count, n = 10, with_ties = FALSE)

# Wrap long pathway descriptions so they don't crowd the left side
reactome_top$Description <- stringr::str_wrap(reactome_top$Description, width = 40)

# Create the clean barplot using ggplot2
p_reactome <- ggplot(reactome_top, aes(x = Count, y = reorder(Description, Count), fill = p.adjust)) +
  geom_bar(stat = "identity") +
  scale_fill_viridis_c(direction = -1) + # Color gradient based on adjusted p-value
  theme_minimal() +
  labs(title = "Top Reactome Pathways",
       x = "Gene Count",
       y = NULL,
       fill = "Adjusted p-val") +
  theme(
    axis.text.y = element_text(size = 9, face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

print(p_reactome)

#Exercise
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


#Pathway analysis
#clusterProfiler
#GO Enrichment analysis

#Installing clusterProfiler
BiocManager::install("clusterProfiler", lib = Sys.getenv("R_LIBS_USER"), INSTALL_opts = "--no-lock", force = TRUE)
BiocManager::install("org.Hs.eg.db", lib = Sys.getenv("R_LIBS_USER"))

#GO Classification
library(clusterProfiler)
library(org.Hs.eg.db)

data(geneList, package="DOSE")
gene <- names(geneList)[abs(geneList) > 2]
head(gene)
[1] "4312"  "8318"  "10874" "55143" "55388" "991"  

ggo <- groupGO(gene     = gene,
              OrgDb    = org.Hs.eg.db,
              ont      = "CC",
             level    = 3,
             readable = TRUE)
head(ggo)

#Visualisation using barplot()
barplot(ggo, 
        showCategory = 10, 
        title = "GO Classification (Cellular Component)",
        color = "p.adjust")
		
#GO Over-representaiton analysis
ego <- enrichGO(gene          = gene,
                universe      = names(geneList),
                OrgDb         = org.Hs.eg.db,
                ont           = "CC",
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.01,
                qvalueCutoff  = 0.05,
        readable      = TRUE)
head(ego)

#GO GSEA
ego3 <- gseGO(geneList     = geneList,
              OrgDb        = org.Hs.eg.db,
              ont          = "CC",
              minGSSize    = 100,
              maxGSSize    = 500,
              pvalueCutoff = 0.05,
              verbose      = FALSE)

#Multi-ontolgy barplot

library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(dplyr)

# 1. Prepare your gene list
data(geneList, package="DOSE")
gene <- names(geneList)[abs(geneList) > 2]

# 2. Run groupGO for all three ontologies
ontologies <- c("BP", "CC", "MF")
ggo_list <- lapply(ontologies, function(o) {
  groupGO(gene     = gene,
          OrgDb    = org.Hs.eg.db,
          ont      = o,
          level    = 3,
          readable = TRUE)
})

# 3. Combine and clean the data frame
ggo_combined <- do.call(rbind, lapply(seq_along(ontologies), function(i) {
  df <- as.data.frame(ggo_list[[i]])
  df$ONTOLOGY <- ontologies[i]
  return(df)
}))

# Filter out zero counts
ggo_combined <- ggo_combined %>% filter(Count > 0)

# --- FILTERING FIX: Keep only the top 8 terms per ontology by highest Count ---
ggo_top <- ggo_combined %>%
  group_by(ONTOLOGY) %>%
  slice_max(order_by = Count, n = 8, with_ties = FALSE) %>%
  ungroup()

# --- TEXT WRAPPING FIX: Wrap long GO descriptions so they don't stretch too wide ---
ggo_top$Description <- stringr::str_wrap(ggo_top$Description, width = 35)

# 4. Create the clean, filtered faceted barplot
p_facet <- ggplot(ggo_top, aes(x = Count, y = reorder(Description, Count), fill = ONTOLOGY)) +
  geom_bar(stat = "identity") +
  facet_wrap(~ ONTOLOGY, scales = "free_y", ncol = 1) +
  scale_fill_brewer(palette = "Set2") +
  theme_minimal() +
  labs(title = "Top GO Classifications Across Ontologies",
       x = "Gene Count",
       y = NULL) + # Removes the redundant "Description" axis title
  theme(
    strip.text = element_text(face = "bold", size = 11),
    axis.text.y = element_text(size = 8, face = "bold"), # Clear, readable font size
    panel.spacing = unit(1.2, "lines"),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

print(p_facet)
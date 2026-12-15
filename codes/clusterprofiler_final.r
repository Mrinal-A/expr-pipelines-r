##Part A — Installation and loading of packages

BiocManager::install(c("clusterProfiler", "org.Hs.eg.db"))
 
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(dplyr)
For Reactome analysis:
BiocManager::install("ReactomePA")
library(ReactomePA)


##Part B — Preparation of the gene list
data(geneList, package="DOSE")
 
gene <- names(geneList)[abs(geneList) > 2]
 
head(gene)

##Part C — GO Classification using groupGO(): The selected genes were classified according to their Gene Ontology terms.
ggo <- groupGO(gene = gene,
           	OrgDb = org.Hs.eg.db,
           	ont = "CC",
           	level = 3,
           	readable = TRUE)
 
head(ggo)

##The groupGO() function classified the genes according to their GO categories at level 3. Visualization : The GO classification was visualized using a bar plot.
barplot(ggo, showCategory = 10,
    	title = "GO Classification (Cellular Component)",
    	color = "p.adjust")

##Part D — GO Enrichment Analysis : GO over-representation analysis was performed using enrichGO().
ego <- enrichGO(gene      	= gene,
            	universe  	= names(geneList),
            	OrgDb     	= org.Hs.eg.db,
            	ont       	= "CC",
            	pAdjustMethod = "BH",
            	pvalueCutoff  = 0.01,
            	qvalueCutoff  = 0.05,
            	readable  	= TRUE)
 
head(ego)
________________________________________
##Part E — GSEA using gseGO(: Gene Set Enrichment Analysis was performed using the complete ranked gene list rather than selecting only genes above a threshold.
ego3 <- gseGO(geneList 	= geneList,
          	OrgDb    	= org.Hs.eg.db,
  	        ont      	= "CC",
          	minGSSize	= 100,
          	maxGSSize	= 500,
          	pvalueCutoff = 0.05,
          	verbose  	= FALSE)
 
head(ego3)



#Part F — GO Analysis of BP, CC and MF
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(dplyr)
 
data(geneList, package="DOSE")
 
gene <- names(geneList)[abs(geneList) > 2]
 
ontologies <- c("BP", "CC", "MF")
GO classification was then performed for each ontology.
ggo_list <- lapply(ontologies, function(o) {
  groupGO(gene = gene,
      	OrgDb = org.Hs.eg.db,
      	ont = o,
      	level = 3,
      	readable = TRUE)
})

##Part G — Combining GO classification results : The results from BP, CC and MF were converted into data frames and combined.
ggo_combined <- do.call(rbind, lapply(seq_along(ontologies), function(i) {
  df <- as.data.frame(ggo_list[[i]])
  df$ONTOLOGY <- ontologies[i]
  return(df)
}))
#GO categories with zero gene counts were removed.
ggo_combined <- ggo_combined %>%
  filter(Count > 0)
#The top eight GO categories from each ontology were selected.
ggo_top <- ggo_combined %>%
  group_by(ONTOLOGY) %>%
  slice_max(order_by = Count, n = 8, with_ties = FALSE) %>%
  ungroup()
#The descriptions were wrapped to improve readability.
ggo_top$Description <- stringr::str_wrap(
  ggo_top$Description,
  width = 35
)

##Part H — Visualization of BP, CC and MF
#The top GO classifications were visualized using a faceted bar plot.
p_facet <- ggplot(
  ggo_top,
  aes(x = Count,
  	y = reorder(Description, Count),
  	fill = ONTOLOGY)
) +
  geom_bar(stat = "identity") +
  facet_wrap(~ ONTOLOGY,
         	scales = "free_y",
         	ncol = 1) +
  scale_fill_brewer(palette = "Set2") +
  theme_minimal() +
  labs(
	title = "Top GO Classifications Across Ontologies",
	x = "Gene Count",
	y = NULL
  ) +
  theme(
	strip.text = element_text(face = "bold", size = 11),
	axis.text.y = element_text(size = 8, face = "bold"),
	panel.spacing = unit(1.2, "lines"),
	plot.title = element_text(face = "bold", hjust = 0.5)
  )
 
print(p_facet)

##Part I — GSEA using an external CSV gene list
A separate GSEA exercise was performed using the supplied CSV file.
my_data <- read.csv(
  "gsea_exercise_genelist.csv",
  header = TRUE
)
 
head(my_data)
The logFC values were used to construct the ranked gene list.
geneList <- my_data$logFC
names(geneList) <- my_data$gene_symbol
 
geneList <- na.omit(geneList)
geneList <- sort(geneList, decreasing = TRUE)
 
head(geneList)
Duplicate gene names were removed.
geneList <- geneList[!duplicated(names(geneList))]
A very small random value was added to resolve exact ties reproducibly.
set.seed(42)
 
geneList <- geneList +
  rnorm(length(geneList),
    	mean = 0,
    	sd = 1e-10)
 
geneList <- sort(geneList, decreasing = TRUE)
Part J — GSEA of the CSV gene list
GSEA was performed using the ranked gene list.
ego_gsea <- gseGO(
  geneList = geneList,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pvalueCutoff = 0.05,
  nPermSimple = 10000,
  verbose = FALSE
)
 
head(ego_gsea)

##Part K — GSEA Dot Plot : A dot plot was generated to visualize the top enriched GO terms.
library(ggplot2)
 
p1 <- dotplot(
  ego_gsea,
  showCategory = 10,
  split = ".sign"
) +
  facet_wrap(~.sign, scales = "free")
 
print(p1)
The plot was saved as:
ggsave(
  filename = "gsea_dotplot.png",
  plot = p1,
  width = 10,
  height = 7,
  dpi = 300
)

##Part L — GSEA Ridge Plot : A ridge plot was generated for visualization of the GSEA results.
p2 <- ridgeplot(
  ego_gsea,
  showCategory = 10
)
 
print(p2)
The plot was saved as:
ggsave(
  filename = "gsea_ridgeplot.png",
  plot = p2,
  width = 10,
  height = 7,
  dpi = 300
)

##Part M — Reactome Pathway Enrichment: Reactome pathway enrichment was performed using the selected genes.
reactome_ego <- enrichPathway(
  gene = gene,
  universe = names(geneList),
  organism = "human",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  readable = TRUE
)
 
head(reactome_ego)

##Part N — Selection of Top Reactome Pathways : The Reactome results were converted into a data frame, and the top 10 pathways based on gene count were selected.
reactome_df <- as.data.frame(reactome_ego)
 
reactome_top <- reactome_df %>%
  slice_max(
	order_by = Count,
	n = 10,
	with_ties = FALSE
  )

##The pathway descriptions were wrapped for better visualization.
reactome_top$Description <- stringr::str_wrap(
  reactome_top$Description,
  width = 40
)


#3Part O — Visualization of Reactome Pathways
#The top 10 Reactome pathways were visualized using a bar plot.
p_reactome <- ggplot(
  reactome_top,
  aes(
	x = Count,
	y = reorder(Description, Count),
	fill = p.adjust
  )
) +
  geom_bar(stat = "identity") +
  scale_fill_viridis_c(direction = -1) +
  theme_minimal() +
  labs(
	title = "Top Reactome Pathways",
	x = "Gene Count",
	y = NULL,
	fill = "Adjusted p-val"
  ) +
  theme(
	axis.text.y = element_text(size = 9, face = "bold"),
	plot.title = element_text(face = "bold", hjust = 0.5)
  )
 
print(p_reactome)

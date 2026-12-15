# ==========================================
# 1. SETUP & WORKING DIRECTORY
# ==========================================
setwd("/home/mahe/urmi/clustering")

# Install packages if not already present
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("limma", "tidyverse", "cluster", "factoextra", "gridExtra"), update = FALSE)

library(limma)
library(tidyverse)
library(cluster)
library(factoextra)
library(gridExtra)

# ==========================================
# 2. MICROARRAY PREPROCESSING & NORMALIZATION
# ==========================================

# Read target file and raw images (Agilent format)
targets <- readTargets("Targets.txt")
RG <- read.maimages(targets$FileName, source = "agilent")

# Generate and save multi-stage density comparison plot
png("density_comparison_three_stages.png", width = 1800, height = 600, res = 120)
par(mfrow = c(1, 3))

# 1. Raw Data
plotDensities(RG, main = "1. Raw Data", legend = FALSE)

# 2. Background Corrected
RG_bgcorrect <- backgroundCorrect(RG, method = "normexp", offset = 50)
plotDensities(RG_bgcorrect, main = "2. Background Corrected", legend = FALSE)

# 3. Within-Array Loess Normalized
MA_norm <- normalizeWithinArrays(RG_bgcorrect, method = "loess")
plotDensities(MA_norm, main = "3. Loess Normalized", legend = "topright")

dev.off()
par(mfrow = c(1, 1))

# Perform Between-Array Quantile Normalization
MA.q <- normalizeBetweenArrays(MA_norm, method = "quantile")

# ==========================================
# 3. DIFFERENTIAL EXPRESSION ANALYSIS (LIMMA)
# ==========================================

design <- modelMatrix(targets, ref = "normal")
fit <- lmFit(MA.q, design)
eb <- eBayes(fit)

# Extract top table for all probes
tt <- topTable(eb, n = nrow(MA.q), adjust.method = "BH")

# Filter significant probes: P-value <= 0.05 and absolute logFC >= 0.5
sig_indices <- which(tt$P.Value <= 0.05 & (tt$logFC >= 0.5 | tt$logFC <= -0.5))
selectedProbes <- MA.q[sig_indices, ]

# Write selected probes to file
write.table(selectedProbes, "outputSelected.txt", row.names = TRUE, col.names = TRUE, sep = "\t")


# ==========================================
# 4. K-MEANS CLUSTERING ON SELECTED PROBES
# ==========================================

# Extract the numeric expression matrix ($M) from the MAList object
expr_matrix <- selectedProbes$M
rownames(expr_matrix) <- rownames(selectedProbes$M)

# Scale/Standardize the expression values across samples for clustering
df_cluster <- t(scale(t(expr_matrix)))
df_cluster <- na.omit(df_cluster)

# Determine Optimal Clusters (Elbow Method)
set.seed(123)
elbow_plot <- fviz_nbclust(df_cluster, kmeans, method = "wss") + 
  ggtitle("Elbow Method (Optimal K)")

# Determine Optimal Clusters (Silhouette Method)
#silhouette_plot <- fviz_nbclust(df_cluster, kmeans, method = "silhouette") + 
  #ggtitle("Silhouette Method (Optimal K)")

print(elbow_plot)
#print(silhouette_plot)

# Perform K-Means Clustering (Example: setting k = 3; adjust based on elbow/silhouette plots)
set.seed(123)
k3 <- kmeans(df_cluster, centers = 3, nstart = 25)

# Visualize K-Means Clusters
cluster_plot <- fviz_cluster(k3, data = df_cluster, geom = "point") + 
  ggtitle("K-Means Clustering of Significant Probes (k = 3)")
print(cluster_plot)

# ==========================================
# MULTI-K K-MEANS COMPARISON (k = 2 to k = 5)
# ==========================================

# Run K-means for different values of k using your scaled expression matrix
set.seed(123)
k2 <- kmeans(df_cluster, centers = 2, nstart = 25)
k3 <- kmeans(df_cluster, centers = 3, nstart = 25)
k4 <- kmeans(df_cluster, centers = 4, nstart = 25)
k5 <- kmeans(df_cluster, centers = 5, nstart = 25)

# Generate cluster plots for each k
p1 <- fviz_cluster(k2, geom = "point", data = df_cluster) + ggtitle("k = 2")
p2 <- fviz_cluster(k3, geom = "point", data = df_cluster) + ggtitle("k = 3")
p3 <- fviz_cluster(k4, geom = "point", data = df_cluster) + ggtitle("k = 4")
p4 <- fviz_cluster(k5, geom = "point", data = df_cluster) + ggtitle("k = 5")

# Arrange and display all four plots together in a 2x2 grid
library(gridExtra)
grid.arrange(p1, p2, p3, p4, nrow = 2)
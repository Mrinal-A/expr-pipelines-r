library(limma)
targets <- readTargets("Targets.txt")
RG <- read.maimages(targets$FileName, source="agilent.mean")
plotMA3by2(RG)
plotDensities(
  RG,
  main = "Density plot before normalization"
)
data1<-plotMA3by2(RG)
MA <- normalizeWithinArrays(
  RG,
  method = "loess",
  bc.method = "normexp",
  offset = 50
)
plotDensities(
  MA,
  main = "Density plot after normalization"
)
data2<-plotMA3by2(MA)
RG.bc <- backgroundCorrect(
  RG,
  method = "normexp",
  offset = 50
)
plotDensities(
  RG.bc,
  main = "background correction"
)
data3<-plotMA3by2(RG.bc)
raw_data <- data.frame(
  A = (log2(RG$G[,1]) + log2(RG$R[,1])) / 2,
  M = log2(RG$R[,1]) - log2(RG$G[,1])
)

bc_data <- data.frame(
  A = (log2(RG.bc$G[,1]) + log2(RG.bc$R[,1])) / 2,
  M = log2(RG.bc$R[,1]) - log2(RG.bc$G[,1])
)

norm_data <- data.frame(
  A = MA$A[,1],
  M = MA$M[,1]
)

# -----------------------------
# Plot 1: Before correction
# -----------------------------

p1 <- ggplot(raw_data, aes(x = A, y = M)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_hline(yintercept = 0, color = "red") +
  theme_minimal() +
  labs(
    title = "Before Background Correction",
    x = "Average Intensity (A)",
    y = "Log Ratio (M)"
  )

# -----------------------------
# Plot 2: After correction
# -----------------------------

p2 <- ggplot(bc_data, aes(x = A, y = M)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_hline(yintercept = 0, color = "red") +
  theme_minimal() +
  labs(
    title = "After Background Correction",
    x = "Average Intensity (A)",
    y = "Log Ratio (M)"
  )

# -----------------------------
# Plot 3: After normalization
# -----------------------------

p3 <- ggplot(norm_data, aes(x = A, y = M)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_hline(yintercept = 0, color = "red") +
  theme_minimal() +
  labs(
    title = "After Within-Array Normalization",
    x = "Average Intensity (A)",
    y = "Log Ratio (M)"
  )

# -----------------------------
# Combine three plots
# -----------------------------
library("patchwork")

combined_plot <- p1 + p2 + p3

print(combined_plot)
design <- modelMatrix(targets, ref = "normal")

fit <- lmFit(MA, design)

eb <- eBayes(fit)

tt <- topTable(
  eb,
  number = Inf,
  adjust.method = "BH"
)
topGenes <- tt[tt[, "P.Value"]<0.001,]
select <- rownames(topGenes)
select <- as.numeric(select)
selectedProbes <- MA[select,]
select <-rownames(tt)[tt$P.Value<=0.05 & (tt$logFC>=0.5 | tt$logFC<=-0.5)]
select <- as.numeric(select)
selectedProbes <- MA[select,]
write.table(selectedProbes, "outputSelected.txt", row.names=T, col.names=T, sep = "\t")



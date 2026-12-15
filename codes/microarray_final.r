#============================================================
# MICROARRAY DATA ANALYSIS USING LIMMA
# ============================================================

# Load the required libraries.
# limma: Microarray data processing and differential expression analysis.
# ggplot2: Creating customized graphs.
# patchwork: Combining multiple ggplot graphs.

library(limma)
library(ggplot2)
library(patchwork)


# ============================================================
# STEP 1: READING THE TARGET FILE
# ============================================================

# Read the Targets.txt file.
# It contains information about the samples, their file names
# and experimental groups (e.g., normal and diseased).

targets <- readTargets("Targets.txt")


# ============================================================
# STEP 2: READING MICROARRAY DATA
# ============================================================

# Read the Agilent microarray data.
#
# source = "agilent":
# Reads standard Agilent Feature Extraction output.
#
# Alternatively:
# source = "agilent.mean":
# Reads Agilent data using mean foreground/background columns.
#
# source = "agilent.median":
# Reads Agilent data using median foreground/background columns.
#
# Select the appropriate source according to your input file format.

RG <- read.maimages(
  targets$FileName,
  source = "agilent"
)

# Display the red and green channel intensity values.

RG$R
RG$G

# If the Agilent files use different column names, specify them manually:
#
# RG <- read.maimages(
#   targets$FileName,
#   source = "agilent",
#   columns = list(
#     R = "rMeanSignal",
#     G = "gMeanSignal"
#   )
# )


# ============================================================
# STEP 3: VISUALIZATION OF RAW MICROARRAY DATA
# ============================================================

# Generate MA plots for the raw microarray data.
#
# MA plot:
# A = Average log intensity of red and green channels.
# M = Log2 ratio between red and green channels.
#
# These plots help identify intensity-dependent bias and
# differences between the microarray samples.

plotMA3by2(RG, prefix = "before_norm")


# Generate density plots of raw intensity distributions.
#
# Density plots show the distribution of fluorescence
# intensities across different microarray samples.
#
# They help identify differences in intensity distributions
# before normalization.

plotDensities(
  RG,
  main = "Density Plot - Raw Data"
)


# ============================================================
# STEP 4: BACKGROUND CORRECTION
# ============================================================

# Perform background correction using the normexp method.
#
# Background correction removes unwanted background noise
# from the measured fluorescence intensities.
#
# method = "normexp":
# Uses a normal-exponential convolution model to estimate
# background noise and correct foreground intensities.
#
# offset = 50:
# Adds a small constant to corrected intensities to prevent
# very low values and stabilize subsequent log transformations.

RG.bc <- backgroundCorrect(
  RG,
  method = "normexp",
  offset = 50
)


# Visualize the intensity distribution after background correction.

plotDensities(
  RG.bc,
  main = "Density Plot - Background Corrected Data"
)


# Generate MA plots after background correction.

plotMA3by2(RG.bc, prefix = "after_background_correction")


# ============================================================
# STEP 5: WITHIN-ARRAY NORMALIZATION
# ============================================================

# Perform within-array normalization using the LOESS method.
#
# Within-array normalization corrects systematic variations
# within individual microarrays, particularly intensity-dependent
# dye bias between the red and green channels.
#
# method = "loess":
# Uses locally weighted regression (LOESS) to correct
# intensity-dependent variation.
#
# Since background correction has already been performed
# in Step 4, it is not repeated here.

MA.norm <- normalizeWithinArrays(
  RG.bc,
  method = "loess"
)


# Visualize density distributions after within-array normalization.

plotDensities(
  MA.norm,
  main = "Density Plot - Within-Array Normalization"
)


# Generate MA plots after within-array normalization.

plotMA3by2(MA.norm, prefix = "after_within_array_normalization")


# ============================================================
# STEP 6: BETWEEN-ARRAY NORMALIZATION
# ============================================================

# Perform between-array normalization using quantile normalization.
#
# Between-array normalization makes the intensity distributions
# across different microarray samples more comparable.
#
# method = "quantile":
# Adjusts the intensity distributions so that all arrays
# have the same empirical distribution.
#
# This helps reduce systematic differences between arrays.

MA.q <- normalizeBetweenArrays(
  MA.norm,
  method = "quantile"
)


# Generate density plots after quantile normalization.

plotDensities(
  MA.q,
  main = "Density Plot - Between-Array Normalization"
)


# Generate MA plots after between-array normalization.

plotMA3by2(MA.q, prefix = "after_between_array_normalization")


# ============================================================
# STEP 7: COMPARING DENSITY PLOTS AT DIFFERENT STAGES
# ============================================================

# Save three density plots in a single PNG image.
#
# png():
# Opens a graphics device to save the plots as an image.
#
# par(mfrow = c(1,3)):
# Arranges three plots horizontally in one row.

png(
  "density_comparison_three_stages.png",
  width = 1800,
  height = 600,
  res = 120
)

par(mfrow = c(1, 3))

# Plot 1: Raw microarray data.

plotDensities(
  RG,
  main = "1. Raw Data",
  legend = FALSE
)

# Plot 2: Background-corrected data.

plotDensities(
  RG.bc,
  main = "2. Background Corrected",
  legend = FALSE
)

# Plot 3: Within-array normalized data.

plotDensities(
  MA.norm,
  main = "3. Within-Array Normalized",
  legend = "topright"
)

# Close the graphics device to save the PNG file.

dev.off()

# Reset the plotting layout to its default setting.

par(mfrow = c(1, 1))


# ============================================================
# STEP 8: COMPARING MA PLOTS BEFORE AND AFTER PROCESSING
# ============================================================

# Calculate A and M values for the first sample BEFORE
# background correction.

raw_data <- data.frame(
  A = (log2(RG$G[, 1]) + log2(RG$R[, 1])) / 2,
  M = log2(RG$R[, 1]) - log2(RG$G[, 1])
)


# Calculate A and M values AFTER background correction.

bc_data <- data.frame(
  A = (log2(RG.bc$G[, 1]) + log2(RG.bc$R[, 1])) / 2,
  M = log2(RG.bc$R[, 1]) - log2(RG.bc$G[, 1])
)


# Extract A and M values AFTER within-array normalization.

norm_data <- data.frame(
  A = MA.norm$A[, 1],
  M = MA.norm$M[, 1]
)


# Extract A and M values AFTER between-array normalization.

quantile_data <- data.frame(
  A = MA.q$A[, 1],
  M = MA.q$M[, 1]
)


# -----------------------------
# Plot 1: Before correction
# -----------------------------

# Create an MA scatter plot using raw intensity values.

p1 <- ggplot(raw_data, aes(x = A, y = M)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_hline(yintercept = 0, color = "red") +
  theme_minimal() +
  labs(
    title = "Raw Data",
    x = "Average Intensity (A)",
    y = "Log Ratio (M)"
  )


# -----------------------------
# Plot 2: After correction
# -----------------------------

# Create an MA plot using background-corrected intensity values.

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
# Plot 3: After within-array normalization
# -----------------------------

# Create an MA plot using LOESS-normalized intensity values.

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
# Plot 4: After between-array normalization
# -----------------------------

# Create an MA plot using quantile-normalized intensity values.

p4 <- ggplot(quantile_data, aes(x = A, y = M)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_hline(yintercept = 0, color = "red") +
  theme_minimal() +
  labs(
    title = "After Between-Array Normalization",
    x = "Average Intensity (A)",
    y = "Log Ratio (M)"
  )


# Combine all four MA plots horizontally.

combined_plot <- p1 + p2 + p3 + p4

# Display the combined plots.

print(combined_plot)


# ============================================================
# STEP 9: CREATING THE DESIGN MATRIX
# ============================================================

# Create the experimental design matrix.
#
# modelMatrix():
# Creates a matrix representing the experimental groups.
#
# ref = "normal":
# Specifies the normal/control group as the reference group.
#
# The design matrix is required for statistical modelling
# and comparison of gene expression between groups.

design <- modelMatrix(
  targets,
  ref = "normal"
)


# ============================================================
# STEP 10: FITTING THE LINEAR MODEL
# ============================================================

# Fit a linear model for each probe using lmFit().
#
# MA.q:
# Between-array normalized microarray data.
#
# design:
# Experimental design matrix.
#
# The linear model estimates differences in gene expression
# between the experimental groups.

fit <- lmFit(
  MA.q,
  design
)


# ============================================================
# STEP 11: EMPIRICAL BAYES ANALYSIS
# ============================================================

# Apply empirical Bayes moderation to the fitted linear model.
#
# eBayes() combines information across genes to moderate
# gene-wise variance estimates.
#
# This improves the reliability of statistical testing,
# particularly when the number of samples is small.

eb <- eBayes(fit)


# ============================================================
# STEP 12: GENERATING THE DIFFERENTIAL EXPRESSION TABLE
# ============================================================

# Extract differential expression results for all probes.
#
# number = Inf:
# Returns results for all probes.
#
# adjust.method = "BH":
# Applies Benjamini-Hochberg correction to control
# the false discovery rate (FDR).
#
# The resulting table contains:
# logFC = Log fold change.
# AveExpr = Average expression.
# t = Moderated t-statistic.
# P.Value = Raw p-value.
# adj.P.Val = Adjusted p-value.
# B = Log-odds of differential expression.

tt <- topTable(
  eb,
  number = Inf,
  adjust.method = "BH"
)


# Display the top differentially expressed probes.

head(tt)


# ============================================================
# STEP 13: SELECTING GENES USING A P-VALUE THRESHOLD
# ============================================================

# Select probes with raw p-values below 0.001.
#
# This identifies probes with strong statistical evidence
# of differential expression before multiple-testing correction.

topGenes <- tt[
  tt$P.Value < 0.001,
]


# Extract the probe identifiers of the selected genes.

select <- rownames(topGenes)


# Extract the corresponding normalized probe expression values.

selectedProbes <- MA.q[select, ]


# ============================================================
# STEP 14: SELECTING DIFFERENTIALLY EXPRESSED GENES
# ============================================================

# Select probes based on:
#
# 1. Adjusted p-value <= 0.05.
#    Indicates statistical significance after multiple-testing correction.
#
# 2. Absolute log fold change >= 0.5.
#
# logFC >= 0.5 indicates upregulated probes.
# logFC <= -0.5 indicates downregulated probes.
#
# Using adjusted p-values helps control the false discovery rate.

select <- rownames(
  tt[
    tt$adj.P.Val <= 0.05 &
    abs(tt$logFC) >= 0.5,
  ]
)


# Extract the normalized expression values of the selected probes.

selectedProbes <- MA.q[select, ]


# ============================================================
# STEP 15: SEPARATING UPREGULATED AND DOWNREGULATED GENES
# ============================================================

# Identify upregulated probes.
#
# These probes have a positive log fold change of at least 0.5.

upregulated <- rownames(
  tt[
    tt$adj.P.Val <= 0.05 &
    tt$logFC >= 0.5,
  ]
)


# Identify downregulated probes.
#
# These probes have a negative log fold change of at least -0.5.

downregulated <- rownames(
  tt[
    tt$adj.P.Val <= 0.05 &
    tt$logFC <= -0.5,
  ]
)


# ============================================================
# STEP 16: EXPORTING THE SELECTED PROBES
# ============================================================

# Extract the M values (log ratios) of the selected probes.
#
# MA.q$M contains normalized log expression ratios.
# These values are exported along with the probe identifiers.

selected_expression <- MA.q$M[
  select,
  ,
  drop = FALSE
]


# Save the selected probe expression values into a text file.
#
# row.names = TRUE:
# Includes probe identifiers.
#
# col.names = TRUE:
# Includes column headers.
#
# sep = "\t":
# Separates values using tabs.

write.table(
  selected_expression,
  "outputSelected.txt",
  row.names = TRUE,
  col.names = TRUE,
  sep = "\t"
)


# Export the complete differential expression results.

write.table(
  tt,
  "Differential_Expression_Results.txt",
  row.names = TRUE,
  col.names = TRUE,
  sep = "\t"
)


# Export upregulated probes.

write.table(
  upregulated,
  "Upregulated_Genes.txt",
  row.names = FALSE,
  col.names = FALSE,
  sep = "\t"
)


# Export downregulated probes.

write.table(
  downregulated,
  "Downregulated_Genes.txt",
  row.names = FALSE,
  col.names = FALSE,
  sep = "\t"
)


# ============================================================
# END OF MICROARRAY DATA ANALYSIS
# ============================================================
```
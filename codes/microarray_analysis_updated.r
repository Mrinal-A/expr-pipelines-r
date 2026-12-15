library(limma)
# Reading target file
targets <- readTargets("Targets.txt")
# Read the data into R
RG <- read.maimages(targets$FileName, source="agilent")

###Task
#MA plot for a specific sample (ex sample2)
plotMA3by2(RG, prefix = "before_norm")

#Normalisation step
MA <- normalizeWithinArrays(RG, method="loess", bc.method = "normexp", offset = 50)
plotMA3by2(MA, prefix = "after_norm")

#### Task
# Density plot after normalizzation

MA.q <- normalizeBetweenArrays(MA, method = "quantile")
# Density plot after quantile normailsation

design <- modelMatrix(targets, ref = "normal")
fit <- lmFit(MA.q, design)
eb <- eBayes(fit)
tb <- topTable (eb, adjust.method="BH")
tt <- topTable(eb, n=nrow(MA.q))

topGenes <- tt[tt[, "P.Value"]<0.001,]
select <- rownames(topGenes)

select <- as.numeric(select)
selectedProbes <- MA.q[select,]


# To extract the original values of the probes from the array

select <-rownames(tt)[tt$P.Value<=0.05 & (tt$logFC>=0.5 | tt$logFC<=-0.5)]

# this will extract all the probes having p value less than 0.05 and log ratio values of >= 0.5 and <= 0.5

# convert them from character vectors to numeric vectors

select <- as.numeric(select)

# 
selectedProbes <- MA.q[select,]

# we extract the original values of all significant genes and try to cluster them for representation.

write.table(selectedProbes, "outputSelected.txt", row.names=T, col.names=T, sep = "\t")

#Task
> RG <- read.maimages(targets, source = "agilent.mean")
> RG
> RG <- read.maimages(targets, source = "agilent")
> RG
> RG$R
> RG <- read.maimages(targets$FileName, source="agilent", columns = list(R = "rMeanSignal", G = "gMeanSignal"))
> RG$R
> x <- read.maimages(targets, source="agilent.mean")
> y <- read.maimages(targets, source="agilent.median")
> y


#Density plots
plotDensities(RG)
MA.p <-normalizeWithinArrays(RG)
plotDensities(MA.p)

##Task
RG_bgcorrect <- backgroundCorrect(RG, method="normexp", offset=50)
RG_bgcorrect_plot <- plotDensities(RG_bgcorrect)
MA_norm <- normalizeWithinArrays(RG, method="loess")
MA_norm_plot <- plotDensities(MA_norm)

#Putting all the plots into one 
png("density_comparison_three_stages.png", width = 1800, height = 600, res = 120)
par(mfrow = c(1, 3))

# 1. Raw Data
plotDensities(RG, main = "1. Raw Data", legend = FALSE)

# 2. Background Corrected
RG_bgcorrect <- backgroundCorrect(RG, method = "normexp", offset = 50)
plotDensities(RG_bgcorrect, main = "2. Background Corrected", legend = FALSE)

# 3. Within-Array Normalized
MA_norm <- normalizeWithinArrays(RG_bgcorrect, method = "loess")
plotDensities(MA_norm, main = "3. Loess Normalized", legend = "topright")

dev.off()
par(mfrow = c(1, 1))
## load edgeR
library('edgeR')

### Input raw count data into edgeR ###
rawdata <- read.table("counts.txt", header=TRUE, row.names=1)

dim(rawdata)
#
## Read a design file with sample information ###
design<- read.table("design.txt", sep ="\t", row.names=1, header =TRUE)

### Make class label ###
group <- factor(design$Group)

# Make DGEList object ###
y <- DGEList(counts=rawdata, group=group)

# Transformation form raw scale ###
### Before and after pre-processing ###
cpm <- cpm(y)
lcpm <- cpm(y, log=TRUE)

### Filter out lowly expressed genes ###
keep <- rowSums(cpm(y)>2) >= 3
table(keep)
y <- y[keep, , keep.lib.sizes=FALSE]
dim(y)
#[1] 18207    11

# Extracting samplenames ###
samplenames <- substring(colnames(y), 1, nchar(colnames(y)))

#### Plot before and after filtering ###
#library(RColorBrewer)
#nsamples <- ncol(y)
#col <- brewer.pal(nsamples, "Paired")
#par(mfrow=c(1,2))
#plot(density(lcpm[,1]), col=col[1], lwd=2, ylim=c(0,0.21), las=2, main="", xlab="")
#title(main="A. Raw data", xlab="Log-cpm")
##abline(v=0, lty=3)
#for (i in 2:nsamples){
# den <- density(lcpm[,i])
# lines(den$x, den$y, col=col[i], lwd=2)
#}
#legend("topright", samplenames, text.col=col, bty="n")
#lcpm <- cpm(y, log=TRUE)
#plot(density(lcpm[,1]), col=col[1], lwd=2, ylim=c(0,0.21), las=2, main="", xlab="")
#title(main="B. Filtered data", xlab="Log-cpm")
#abline(v=0, lty=3)
#for (i in 2:nsamples){
#   den <- density(lcpm[,i])
#   lines(den$x, den$y, col=col[i], lwd=2)
#}
#legend("topright", samplenames, text.col=col, bty="n")
########################################

### Before normalization ###
preNorm <- y

### Normalization for composition bias
y <- calcNormFactors(y)
y$samples

#### Box-plot between normalized and unnormalized ###
### https://www.bioconductor.org/help/workflows/RNAseq123/ ####
#x2 <- y
#x2$samples$norm.factors <- 1
#x2$counts[,1] <- ceiling(x2$counts[,1]*0.05)
#x2$counts[,2] <- x2$counts[,2]*5

par(mfrow=c(1,2))
lcpm <- cpm(preNorm, log=TRUE)
boxplot(lcpm, las=2, col=col, main="")
title(main="Unnormalised data",ylab="Log-cpm")
#x2 <- calcNormFactors(x2)  
#x2$samples$norm.factors

## [1] 0.0547 6.1306 1.2293 1.1705 1.2149 1.0562 1.1459 1.2613 1.1170

lcpm <- cpm(y, log=TRUE)
boxplot(lcpm, las=2, col=col, main="")
title(main="Normalised data",ylab="Log-cpm")


### groups: control D7COC D7EV
############### Estimate dispersion ###
###y <- estimateDisp(y,deisgn)
y <- estimateCommonDisp(y)
y <- estimateTagwiseDisp(y)

### Result for control - test ####
et1 <- exactTest(y, pair=c("control","test"))
res <- topTags(et1)

classResult <- topTags(et1, n=nrow(et1$table))
write.table(classResult, file="classResult.txt", sep = "\t")

#### Heatmap clustering ####
logCPM <- cpm(y, prior.count=2, log=TRUE)
#rownames(logCPM) <- y$genes$Symbol
#colnames(logCPM) <- paste(y$samples$group, 1:2, sep="-")

o1 <- order(et1$table$PValue)
logCPM.con.D7COC <- logCPM[o1[1:30],]

logCPM.con.D7COC <- t(scale(t(logCPM.con.D7COC)))
library(gplots)
col.pan <- colorpanel(100, "blue", "white", "red")
pdf("con_D7COC_heatmap.pdf")
heatmap.2(logCPM.con.D7COC, col=col.pan, Rowv=TRUE, scale="none", trace="none", dendrogram="both", cexRow=1, cexCol=1.4, density.info="none", margin=c(10,9), lhei=c(2,10), lwid=c(2,6))
dev.off()

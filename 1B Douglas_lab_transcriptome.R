library(ggplot2)
library(ashr)
library(tximport)
library(readr)
library(tximportData)
library(DESeq2)
rm (list=ls())
dataInd <- read.csv("indices/sampleIndex.csv", stringsAsFactors=F)
dataInd
dataInd <- subset(dataInd, sex == "f")
genes <- read.csv("indices/gene_map.csv")
colnames(genes) <- c("transcript", "gene")
dim(genes)
head(genes)
files <- file.path("salmon_outputs", dataInd$folder, "quant.sf")

txCounts <- tximport(files, type="salmon", tx2gene=genes)

dds <- DESeqDataSetFromTximport(txCounts, colData=dataInd, design= ~ microbiota)

class(dds)
dds
head(assay(dds))
colData(dds)

dds <- dds[rowMeans(assay(dds)) > 1,]
dim(dds)


#how many counts do I have per library?
barplot(colSums(assay(dds)))
#yes you do need to normalise

myrLogReads <- rlog(dds)	#rlog is a magic way to normalise your reads
barplot(colSums(assay(myrLogReads)))


#do a principal components analysis
myPca <- prcomp(t(assay(myrLogReads)))
summary(myPca)
plot(PC2 ~ PC1, data=myPca$x, col=ifelse(colData(myrLogReads)$microbiota=="gn", "black", "red"), pch=ifelse(colData(myrLogReads)$microbiota=="gn", 1, 2))
#this plots your PCA, and sets colour (col) to red for axenics, and shape (pch) to triales. black circles for gnotobiotes.

plot(assay(dds)[,3] ~ assay(dds)[,4])

#now start to do the differential expression analysis
dds <- DESeq(dds)
res <- results(dds)
res
summary(res)

resultsNames(dds)
resLFC <- lfcShrink(dds, coef="microbiota_gn_vs_ax", type="apeglm")
resLFC

resOrdered <- res[order(res$pvalue),]
resOrdered
summary (resOrdered)

sum(res$padj <= 0.1, na.rm=TRUE)
res05 <- results(dds, alpha=0.1)
summary(res05)
sum(res05$padj <= 0.05, na.rm=TRUE)
res05_subset <- subset(res05, padj <= 0.1)
nrow(res05_subset)
res05_subset$geneID <- rownames(res05_subset)
dim(res05)
dim(res05_subset)

plotMA(res, ylim=c(-2,2))
plotMA(resLFC, ylim=c(-2,2))
idx <- identify(res$baseMean, res$log2FoldChange)
rownames(res)[idx]

resultsNames(dds)
resNorm <- lfcShrink(dds, coef=2, type="normal")
resAsh <- lfcShrink(dds, coef=2, type="ashr")

par(mfrow=c(1,3), mar=c(4,4,2,1))
xlim <- c(1,1e5); ylim <- c(-3,3)
plotMA(resLFC, xlim=xlim, ylim=ylim, main="apeglm")
plotMA(resNorm, xlim=xlim, ylim=ylim, main="normal")
plotMA(resAsh, xlim=xlim, ylim=ylim, main="ashr")

##################################################################
##	look for overlap between DE genes and GO terms of interest	##
##################################################################

	#upload genome GO annotations
load("indices/goAnnotsToGene.Rdata")
class(goAnnotsToGene)

	#upload index of FBid to gene name, and add it to the results table
geneNames <- read.csv("indices/genes.csv")
dim(res05_subset)
res05_subset <- merge(as.data.frame(res05_subset), geneNames, by.x="geneID", by.y="gene_id", all.x=T, all.y=F)
dim(res05_subset)

	#write output to file
write.csv(res05_subset, "Douglas_lab_transcriptome_DEgenes_p0.1.csv", row.names=F, quote=F)

	#heatmap
library(superheat)
mySigRlogTrans <- t(assay(mySigRlog))
rownames(mySigRlogTrans) <- colData(mySigRlog)$microbiota
pdf("DM1_heatmap.pdf")
superheat(mySigRlogTrans, scale=T, pretty.order.rows=T, pretty.order.cols=F, heat.pal=c("purple4", "purple", "white", "orange", "darkorange"), yt=res05_subset$log2FoldChange, yt.axis.name="log2 FC", order.cols=order(res05_subset$log2FoldChange), smooth.heat=T, grid.hline.col="white", grid.vline.col="white")
dev.off()

##########################################
##	identify sets of genes per GO term	##
##########################################

neuropeptides <- goAnnotsToGene$MF["GO:0005184"][[1]]
hormoneMF <- goAnnotsToGene$MF["GO:0005179"][[1]]
extracellularRegion <- goAnnotsToGene$CC["GO:0005576"][[1]]
extracellularSpace <- goAnnotsToGene$CC["GO:0005615"][[1]]
peptidebinding <- goAnnotsToGene$MF ["GO:0042277"][[1]]
signalTransduction <- goAnnotsToGene$BP["GO:0007165"][[1]]
receptorbinding <- goAnnotsToGene$MF ["GO:0005102"][[1]]
enteroendocrinecelldifferentiation <- goAnnotsToGene$BP [" GO:0035883	"][[1]]
reytGenes <- c("FBgn0001137", "FBgn0003984", "FBgn0027109", "FBgn0030964", "FBgn0032336", "FBgn0034935", "FBgn0036713", "FBgn0037976", "FBgn0038199", "FBgn0284084", "FBgn0004168", "FBgn0265137", "FBgn0004598", "FBgn0023179", "FBgn0004509", "FBgn0004168", "FBgn0004959", "FBgn0262728", "FBgn0023091", "FBgn0004648")
signallingReceptorBinding <- goAnnotsToGene$MF["GO:0005102"][[1]]
intestinalstemcellhomeostastis <- goAnnotsToGene$BP ["GO:0036335"][[1]]
RTKs <- goAnnotsToGene$MF["GO:0004714"][[1]]
receptorLigandActivity <- goAnnotsToGene$MF["GO:0048018"][[1]]
proteinTyrosineKinase <- goAnnotsToGene$MF["GO:0004713"][[1]]

neuropeptidesDF <- data.frame(GOname="neuropeptides", GOid="GO:0005184", gene=unique(neuropeptides))
hormoneDF <- data.frame(GOname="hormone", GOid="GO:0005179", gene=unique(hormoneMF))
extracellularRegionDF <- data.frame(GOname="extracellularRegion", GOid="GO:0005576", gene=unique(extracellularRegion))
extracellularSpaceDF <- data.frame(GOname="extracellularSpace", GOid="GO:0005615", gene=unique(extracellularSpace))
peptidebindingDF <- data.frame(GOname="peptidebinding", GOid="GO:0042277", gene=unique(peptidebinding))
signalTransductionDF <- data.frame(GOname="signalTransduction", GOid="GO:0007165", gene=unique(signalTransduction))
intestinalstemcellhomeostastisDF <- data.frame(GOname="intestinalstemcellhomeostastis", GOid="GO:0036335", gene=unique(intestinalstemcellhomeostastis))
receptorbindingDF <- data.frame(GOname="receptorbinding", GOid="GO:0005102", gene=unique(receptorbinding))
reytGenesDF <- data.frame(GOname="stuffFromLiterature", GOid=NA, gene=unique(reytGenes))
signallingReceptorBindingDF <- data.frame(GOname="signalling receptor binding", GOid="GO:0005102", gene=unique(signallingReceptorBinding))
RTKsDF <- data.frame(GOname="Transmembrane receptor protein tyrosine kinase activity", GOid="GO:0004714", gene=unique(RTKs))
receptorLigandActivityDF <- data.frame(GOname="Receptor ligand activity", GOid="GO:0048018", gene=unique(receptorLigandActivity))
proteinTyrosineKinaseDF <- data.frame(GOname="Protein tyrosine kinase activity", GOid="GO:0004713", gene=unique(proteinTyrosineKinase))

myGenes <- rbind(neuropeptidesDF, hormoneDF, extracellularRegionDF, extracellularSpaceDF, peptidebindingDF, signalTransductionDF, intestinalstemcellhomeostastisDF, receptorbindingDF, reytGenesDF, signallingReceptorBindingDF, RTKsDF, receptorLigandActivityDF, proteinTyrosineKinaseDF)

myGenesMerged <- merge(myGenes, geneNames, by.x="gene", by.y="gene_id")
head(myGenesMerged)

myGenesMerged$DE <- ifelse(myGenesMerged$gene %in% res05_subset$geneID, "+", "-")

	#write to file
write.csv(myGenesMerged, "listOfGenes_FBids.csv", row.names=F, quote=F)

###########################################
##	adam plotting his favourite genes... ##
###########################################

plot(assay(myrLogReads)[rownames(myrLogReads)=="FBgn0053816",] ~ colData(myrLogReads)$microbiota, main="His1:CG33816", xlab="", ylab="rLog reads")
plot(assay(myrLogReads)[rownames(myrLogReads)=="FBgn0023495",] ~ colData(myrLogReads)$microbiota, main="Lip3", xlab="", ylab="rLog reads")

dev.new()
plot(assay(myrLogReads)[rownames(myrLogReads)=="FBgn0000055",] ~ colData(myrLogReads)$microbiota, main="Adh", xlab="", ylab="rLog reads")

adhDat <- data.frame(rlog=assay(myrLogReads)[rownames(myrLogReads)=="FBgn0000055",], colData(myrLogReads))
levels(adhDat$microbiota) <- c("Axenic", "5 spp. microbiota")
adhStats<-res[rownames(res)=="FBgn0000055",]
sts <- paste(
	"log2FC=",
	signif(adhStats[1,2],2),
	"\np=",
	signif(adhStats[1,5],2),
	sep=""
	)
p1 <- ggplot(data=adhDat, aes(x=microbiota, y=rlog, color=microbiota))
p2 <- p1 +
	geom_point() +
	scale_color_manual(values=c("Axenic" = "black", "5 spp. microbiota" = "dodgerblue")) +
	theme_bw() +
	ylab("rLog reads") +
	xlab(NULL) +
	ggtitle("Adh") +
	theme(legend.position="none") +
	annotate("text", x=1.5, y=13.95, label=sts)
p2

pdf(h=2.5, w=2.5, "adh_rlog_boxplot.pdf")
print(p2)
dev.off()
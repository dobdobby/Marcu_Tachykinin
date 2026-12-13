rm(list=ls())

library(reshape2)
library(ggplot2)

setwd("/Volumes/thirdeyesqueegee/Dobslab Dropbox/Adam Dobson/TK manuscript/16S")

d <- read.csv("level-5.csv")
dim(d)
colnames(d)

d <- droplevels(subset(d, Group=="wD"))
dim(d)

	#retain just data columns
d <- d[,2:517]

	#total N counts per sample
nCountsPerSample <- rowSums(d)

	#most prominent bacteria (from visual inspection of barplots in QIIME)
topBact <- c(
"d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Pseudomonadales_650611.f__Pseudomonadaceae",
"d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Enterobacterales_A_737866.f__Enterobacteriaceae_A",
"d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Acetobacterales.f__Acetobacteraceae",
"d__Bacteria.p__Firmicutes_D.c__Bacilli.o__Lactobacillales.f__Lactobacillaceae",
"d__Bacteria.p__Firmicutes_D.c__Bacilli.o__Bacillales_B_306089.f__Bacillaceae_H_294103",
"d__Bacteria.p__Firmicutes_D.c__Bacilli.o__Staphylococcales.f__Staphylococcaceae",
"d__Bacteria.p__Firmicutes_A.c__Clostridia_258483.o__Lachnospirales.f__Lachnospiraceae",
"d__Bacteria.p__Firmicutes_D.c__Bacilli.o__Lactobacillales.f__Enterococcaceae")

dd <- d[,colnames(d) %in% topBact]
dim(dd)

	#calculate proportion per family
props <- data.frame(apply(dd, 2, function(x){x/nCountsPerSample}))
props
props$otherBacteria <- (nCountsPerSample - rowSums(dd)) / nCountsPerSample
props$samp <- 1:nrow(props)

propsLong <- melt(props, id.vars="samp")
colnames(propsLong)[2:3] <- c("Bacterial_family", "proportion")
newNames <- strsplit(as.character(propsLong$Bacterial_family), "f__")
newNames <- unlist(lapply(newNames, function(x){return(x[2])}))
newNames[which(is.na(newNames))] <- "low-abundance taxa (sum)"
propsLong$Bacterial_family <- newNames
#propsLong$Bacterial_family <- factor(propsLong$Bacterial_family)
#meanProps <- with(propsLong, tapply(proportion, Bacterial_family, mean))
#propsLong$Bacterial_family <- factor(propsLong$Bacterial_family, levels=levels(propsLong$Bacterial_family)[rev(rank(meanProps))])


p1 <- ggplot(propsLong, aes(x=Bacterial_family, y=proportion, fill=Bacterial_family)) +
	geom_boxplot(size = 0.5, alpha = 1, col="slategrey", outlier.shape=NA) 	+ 
#	geom_jitter(col="grey", alpha = 0.75, width=0.2) +
	labs (title = "Microbiome - dominant families", x = "Family", y = "Proportion ASVs per sample") +
	theme_bw() + 
	theme(legend.position="none") +
	coord_flip()
	theme(axis.text.x = element_text(angle=90))

pdf(h=4, w=4, file="level-5.pdf")
print(p1)
dev.off()
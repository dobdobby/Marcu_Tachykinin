rm(list=ls())

library(ggplot2)

setwd("~/Dobslab Dropbox/Adam Dobson/microhealth/Akh_staining/20230320_CC_AxAp")

d <- read.csv("20230320_AxAp.csv")

nrow(d)
d <- d[complete.cases(d),]
nrow(d)

colnames(d)

	#AKH staining
plot594 <- ggplot(d, aes(x=microbiota, y=X594, fill=microbiota)) +
	geom_boxplot(size = 0.5, outlier.shape=NA, col="slategrey") +
	geom_jitter(col="darkgrey") +
	scale_fill_manual(values=c("red", "black")) +
	labs(y = "anti-AKH (AU)", x="") +
	theme_bw()

plot594

with(d, wilcox.test(X594[microbiota=="Ax"], X594[microbiota=="Ap"]))

with(d, t.test(X594[microbiota=="Ax"], X594[microbiota=="Ap"]))

pdf("20230320_AxAp_Akh.594.peptide.pdf", h=2, w=2)
plot594 +
	theme(legend.position="none")
dev.off()
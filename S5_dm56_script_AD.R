d <- read.csv("DaGS_TkRNAi_CFU.csv")


library(emmeans)
library(car)
library(ggplot2)
library(readr)
library(ggplot2)
library(multcompView)
library(dplyr)
library(Hmisc)
library(ggh4x)
library(ggpubr)
library(legendry)

str(d)

head(d)
d$RU <- as.factor(d$RU)
levels(d$RU) <- c("RU-", "RU+")
d$Genotype <- with(d, factor(Genotype, levels=rev(levels(as.factor(Genotype)))))
levels(d$Genotype) <- c("W.T.", "UAS-Tk-RNAi")

with(d, table(list(Genotype, RU)))

set.seed(1)
p2 <- ggplot(d,aes(x=RU, y=CFU_fly)) +
	geom_violin(size = 0.5, alpha = 1, col="black", outlier.shape=NA) +
#	scale_fill_manual(values=c("black", "red")) +	
	geom_jitter(alpha = 0.75, width=0.2, color="slategrey") +
	labs (title = "CR DaGS, CFU", x = NULL, y = "CFU/fly") +
	theme_bw() + 
	theme(legend.position="none") +
  scale_y_continuous(trans='log2') +
  facet_wrap(. ~ Genotype)

p2

pdf("dm56_CFU.pdf", h=2, w=4)
print(p2)
dev.off()

m1 <- lm(log2(CFU_fly) ~ Genotype * RU, d)
Anova(m1, type="3")
myPairs <- pairs(emmeans(m1, ~ Genotype * RU))
myPairs

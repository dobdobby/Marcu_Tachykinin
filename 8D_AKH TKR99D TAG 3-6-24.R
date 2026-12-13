rm(list=ls())

library(ggpubr)
library(car)
library(ggplot2)
library(emmeans)
library(readr)
library(multcompView)
library(dplyr)
library(Hmisc)
library(ggh4x)

options(na.action="na.fail", contrasts=c("contr.sum", "contr.poly"))
setwd("~/Dobslab Dropbox/SanninoDave/TAG experiments/self made TAG")

d <- read.csv("AKH TKR99D TAG 3-6-24.csv", stringsAsFactors=T)

levels(d$Bacteria)
d$Bacteria <- with(d, factor(Bacteria, levels=rev(levels(Bacteria))))

levels(d$Genotype)
levels(d$Genotype) <- c("Akh-Gal4/UAS-TkR99D-RNAi", "Akh-Gal4/+", "+/UAS-TkR99D-RNAi")
d$Genotype <- with(d, factor(Genotype, levels=levels(Genotype)[c(2,1,3)]))

summary_df2 <- d %>%
  group_by(Bacteria, Genotype) %>%
  summarise(n = n())	

p1 <- 

ggplot(d,aes(x=interaction(Bacteria, Genotype),y=TAG_mg)) +
	geom_boxplot(size = 0.5, alpha = 1, col="slategrey", aes(fill=Bacteria), outlier.shape=NA) +
	geom_jitter(col="grey", alpha = 0.75, width=0.2) +
	scale_fill_manual(values=c("black", "red")) + 
	labs (title = "TAG", x = "Microbiota", y = "TAG µg/mg") +
	theme_bw() + 
	theme(legend.position="none") +
	geom_text(aes(x = interaction(Bacteria, Genotype), y = 4, label = paste("n=", n, sep="")), data = summary_df2) +
	scale_x_discrete(NULL, guide="axis_nested")
p1

pdf(file="AKH TKR99D TAG 3-6-24.pdf", h=4, w=4)
print(p1)
dev.off()

##################
##	modelling	##
##################

m1 <- lm(TAG_mg ~ Bacteria * Genotype, d)
Anova(m1, type="3")

emmip(m1, ~ microbiota | geno, CIs=T)
pairs(emmeans(m1, ~ Bacteria * Genotype))

pairs(emmeans(m1, ~ Bacteria * Genotype), by=c("Genotype"))

p4 <- emmip(m1, ~ Bacteria | Genotype, 
            CIs=T, 
            dotarg=list(col=c("red", "black", "red", "black", "red", "black")), 
            CIarg=list(col=c("red", "black", "red", "black", "red", "black")))
p5 <- p4 + theme_bw() + facet_wrap(Genotype ~ ., ncol=3)
p5

pdf(file="AKH TKR99D TAG 3-6-24_interactions_byGenotype.pdf", h=2, w=4)
print(p5)
dev.off()

pairs(emmeans(m1, ~ Bacteria * Genotype), by=c("Bacteria"))
p6 <- emmip(m1, ~ Genotype | Bacteria, 
            CIs=T, 
            dotarg=list(col=rep(c("black", "red"), each=3)), 
            CIarg=list(col=rep(c("black", "red"), each=3)))
p7 <- p6 + theme_bw() + facet_wrap(Bacteria ~ ., ncol=3)
p7

pdf(file="AKH TKR99D TAG 3-6-24_interactions_byMicrobiota.pdf", h=2, w=4)
print(p7)
dev.off()

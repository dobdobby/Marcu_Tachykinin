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

setwd("~/Dobslab Dropbox/SanninoDave/TAG experiments/SYA no preservatives/Homebrew TAG/dILP2 TAG")

d <- read.csv("dilp2 x TKR99D TAG 3-27-24.csv", stringsAsFactors=T)

levels(d$Bacteria)
d$Bacteria <- with(d, factor(Bacteria, levels=c("Ax", "Ap")))

levels(d$RU)
levels(d$RU) <- c("-RU", "+RU")

summary_df2 <- d %>%
  group_by(Bacteria, RU) %>%
  summarise(n = n())	

p1 <- ggplot(d,aes(x=interaction(Bacteria, RU),y=TAG_mg)) +
	geom_boxplot(size = 0.5, alpha = 1, col="slategrey", aes(fill=Bacteria), outlier.shape=NA) +
	geom_jitter(col="grey", alpha = 0.75, width=0.2) +
	scale_fill_manual(values=c("black", "red")) + 
	labs (x = "Microbiota", y = "TAG µg/mg") +
	theme_bw() + 
	theme(legend.position="none") +
#	geom_text(aes(x = interaction(Bacteria, RU), y = 4, label = paste("n=", n, sep="")), data = summary_df2) +
	scale_x_discrete(NULL, guide="axis_nested")
p1

pdf(file="dilp2 x TKR99D TAG 3-27-24.pdf", h=2, w=2)
print(p1)
dev.off()

##################
##	modelling	##
##################

m1 <- lm(TAG_mg ~ Bacteria * RU, d)
Anova(m1, type="3")

m2 <- update(m1, . ~ Bacteria + RU)
Anova(m2, type="3")

emmip(m1, ~ microbiota | geno, CIs=T)
pairs(emmeans(m1, ~ Bacteria * RU))

write.csv(pairs(emmeans(m1, ~ Bacteria * RU)), file="dilp2 x TKR99D TAG 3-27-24_pairs.csv", row.names=F, quote=F)

pairs(emmeans(m1, ~ Bacteria * RU), by=c("RU"))

p4 <- emmip(m1, ~ Bacteria | RU, 
            CIs=T, 
            dotarg=list(col=c("black", "red", "black", "red")), 
            CIarg=list(col=c("black", "red", "black", "red")))
p5 <- p4 + theme_bw() + facet_wrap(RU ~ ., ncol=3)
p5

pdf(file="dilp2 x TKR99D TAG 3-27-24_interactions.pdf", h=4, w=4)
print(p5)
dev.off()

#pairs(emmeans(m1, ~ Bacteria * RU), by=c("Bacteria"))
#p6 <- emmip(m1, ~ RU | Bacteria, 
#            CIs=T, 
#            dotarg=list(col=rep(c("black", "red"), each=3)), 
#            CIarg=list(col=rep(c("black", "red"), each=3)))
#p7 <- p6 + theme_bw() + facet_wrap(Bacteria ~ ., ncol=3)
#p7

#pdf(file="AKH TKR99D TAG 3-6-24_interactions_byMicrobiota.pdf", h=2, w=4)
#print(p7)
#dev.off()

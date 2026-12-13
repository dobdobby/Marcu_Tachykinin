rm(list=ls())

setwd("~/Dobslab Dropbox/MarcuDiana/DM21")
# set working directory, "" this is for character string that has text that is an input 
getwd()
list.files()
read.csv("tkrnaiv330743_TAG.csv")-> DM21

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

str(DM21)

colnames(DM21)[c(15,16)] <- c("Microbiome", "RU")

DM21$Microbiome <- as.factor(DM21$Microbiome)
DM21$RU <- as.factor(DM21$RU)
levels(DM21$RU) <- c("-RU", "+RU")

summary_df2 <- DM21 %>%
  group_by(Microbiome, RU) %>%
  summarise(n = n())		
p2 <- ggplot(DM21,aes(x=interaction(Microbiome, RU), y=TAG_mg)) +
	geom_violin(size = 0.5, alpha = 1, col="slategrey", aes(fill=Microbiome)) +
	scale_fill_manual(values=c("black", "dodgerblue")) +	
#	geom_jitter(alpha = 0.75, width=0.2, aes(color=RU)) +
	geom_jitter(alpha = 0.75, width=0.2, color="grey") +
	stat_summary(fun.data = "mean_cl_boot", geom = "pointrange", colour = "white") +
#	scale_color_manual(values=c("darkred", "hotpink", "darkred", "hotpink", "darkred", "hotpink")) + 
	labs (title = "TAG stores", x = "Microbiota", y = "TAG µg / mg") +
	theme_bw() + 
	theme(legend.position="none") +
	geom_text(aes(x = interaction(Microbiome, RU), y = 2.5, label = paste("n=", n, sep="")), data = summary_df2) +
	scale_x_discrete(NULL, guide="axis_nested")
p2

m1 <- lm(TAG_mg ~ Microbiome * RU, DM21)
Anova(m1, type="3")
myPairs <- pairs(emmeans(m1, ~ Microbiome * RU))
myPairs

p3 <- p2 + ylim(0,23) +
	geom_bracket(xmin = 1, xmax = 2, y.position = 17.5, label = "t = 6.20, p < 0.0001", label.size=3.2) +
	geom_bracket(xmin = 1, xmax = 3, y.position = 20, label = "t = 6.41, p < 0.0001", label.size=3.2)+
	geom_bracket(xmin = 2, xmax = 4, y.position = 22.5, label = "t = -4.89, p < 0.0001", label.size=3.2) +
	geom_bracket(xmin = 3, xmax = 4, y.position = 17.5, label = "t = -5.07, p < 0.0001", label.size=3.2)
p3

pdf("DM21_TAG_AD.pdf", h=2, w=4)
print(p3)
dev.off()

p4 <- ggplot(droplevels(subset(DM21, Microbiome=="CV")),aes(x=RU, y=TAG_mg)) +
	geom_boxplot(size = 0.5, alpha = 1, col="slategrey", aes(fill=RU), outlier.shape=NA) +
	scale_fill_manual(values=c("black", "red")) +	
#	geom_jitter(alpha = 0.75, width=0.2, aes(color=RU)) +
	geom_jitter(alpha = 0.75, width=0.2, color="grey") +
#	stat_summary(fun.data = "mean_cl_boot", geom = "pointrange", colour = "white") +
#	scale_color_manual(values=c("darkred", "hotpink", "darkred", "hotpink", "darkred", "hotpink")) + 
	labs (title = "TAG stores", x = "Microbiota", y = "TAG µg / mg") +
	theme_bw() + 
	theme(legend.position="none") #+
#	geom_text(aes(x = interaction(Microbiome, RU), y = 2.5, label = paste("n=", n, sep="")), data = summary_df2) +
#	scale_x_discrete(NULL, guide="axis_nested")
p4


pdf("DM21_TAG_AD_cvOnly.pdf", h=2, w=2)
print(p4)
dev.off()
rm(list=ls())

library(ggplot2)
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
library(car)

options(na.action="na.fail", contrasts=c("contr.sum", "contr.poly"))

getwd()
setwd("~/Dobslab Dropbox/MarcuDiana/DM37")
read.csv("TAG.csv")->DM37
str(DM37)

DM37$Microbes <- as.factor(DM37$Microbes)
levels(DM37$Microbes)
DM37$Microbes <- factor(DM37$Microbes, levels=c("AX", "LB", "AP"))
levels(DM37$Microbes) <- c("Ax", "Lb", "Ap")

DM37$RU <- as.factor(DM37$RU)
levels(DM37$RU) <- c("-RU", "+RU")

DM37$Grouping <- with(DM37, factor(paste(Microbes, RU)))
levels(DM37$Grouping)
DM37$Grouping <- factor(DM37$Grouping, levels=levels(DM37$Grouping)[c(3:6, 1, 2)])
levels(DM37$Grouping)
levels(DM37$Microbes)
DM37$Microbes <- factor(DM37$Microbes, levels=c("Ax", "Lb", "Ap"))

library(ggplot2)

summary_df2 <- DM37 %>%
  group_by(RU, Microbes) %>%
  summarise(n = n())	
p2 <- ggplot(DM37,aes(x=interaction(RU, Microbes), y=TAG_mg)) +
	geom_violin(size = 0.5, alpha = 1, col="slategrey", aes(fill=Microbes)) +
	scale_fill_manual(values=c("black", "purple", "red")) + 
	geom_jitter(alpha = 0.75, width=0.2, aes(color=RU)) +
#	geom_jitter(alpha = 0.75, width=0.2, color="grey") +
	stat_summary(fun.data = "mean_cl_boot", geom = "pointrange", colour = "white") +
	scale_color_manual(values=c("darkred", "hotpink")) +
	labs (title = "TAG stores", x = "Microbiota", y = "TAG µg / mg") +
	theme_bw() + 
	theme(legend.position="none") +
	geom_text(aes(x = interaction(RU, Microbes), y = 0.5, label = paste("n=", n, sep="")), data = summary_df2) +
	scale_x_discrete(NULL, guide="axis_nested")
p2

m1 <- lm(TAG_mg ~ Microbes * RU, DM37)
Anova(m1, type="3")
myPairs <- pairs(emmeans(m1, ~ Microbes * RU), by="Microbes")
myPairs

pairs(emmeans(m1, ~ Microbes * RU))

p3 <- p2 + ylim(0,12.5) +
	geom_bracket(xmin = 1, xmax = 2, y.position = 11, label = "t = 2.62, p = 0.01", label.size=3.2) +
	geom_bracket(xmin = 3, xmax = 4, y.position = 11, label = "t = 1.49, p = 0.14", label.size=3.2)+
	geom_bracket(xmin = 5, xmax = 6, y.position = 11, label = "t = -2.41, p = 0.02", label.size=3.2) 
p3

pdf("DM37_TAG_AD.pdf", h=2, w=4)
print(p3)
dev.off()
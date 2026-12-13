rm(list=ls())

setwd("~/Dobslab Dropbox/MarcuDiana/DM23")
# set working directory, "" this is for character string that has text that is an input 
getwd()
list.files()
read.csv("V103668_AD.csv")-> DM23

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

str(DM23)

DM23$Microbiome <- as.factor(DM23$Microbiome)
DM23$RU <- as.factor(DM23$RU)
levels(DM23$RU) <- c("-RU", "+RU")

summary_df2 <- DM23 %>%
  group_by(Microbiome, RU) %>%
  summarise(n = n())		
p2 <- ggplot(DM23,aes(x=interaction(Microbiome, RU), y=TAG_mg)) +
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

m1 <- lm(TAG_mg ~ Microbiome * RU, DM23)
Anova(m1, type="3")
myPairs <- pairs(emmeans(m1, ~ Microbiome * RU))
myPairs

p3 <- p2 + ylim(0,55) +
	geom_bracket(xmin = 1, xmax = 2, y.position = 47.5, label = "t = 3.8, p = 0.0042", label.size=3.2)  +
	geom_bracket(xmin = 1, xmax = 3, y.position = 52.5, label = "t = 6.1, p < 0.0001", label.size=3.2)  +
	geom_bracket(xmin = 3, xmax = 4, y.position = 42.5, label = "t = -4.9, p < 0.0003", label.size=3.2)
p3

pdf("DM23_TAG_AD.pdf", h=2, w=4)
print(p3)
dev.off()
rm(list=ls())

setwd("~/Dobslab Dropbox/Adam Dobson/TK manuscript/data+scripts/Fig6/6F")
# set working directory, "" this is for character string that has text that is an input 
getwd()
list.files()
read.csv("TAG-Analysis-Alldata-elavGSTKR99DRNAi.csv", stringsAsFactors=T)-> JHB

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

str(JHB)

colnames(JHB)[2:3] <- c("RU","Microbiota")
levels(JHB$Microbiota) <- c("Ap", "Ax")
levels(JHB$RU) <- c("RU-", "RU+")
colnames(JHB)[15] <- "TAG_mg"

JHB$Microbiota <- with(JHB, factor(Microbiota, levels=rev(levels(Microbiota))))

summary_df2 <- JHB %>%
  group_by(Microbiota, RU) %>%
  summarise(n = n())		
p2 <- ggplot(JHB,aes(x=interaction(Microbiota, RU), y=TAG_mg)) +
	geom_boxplot(size = 0.5, alpha = 1, col="slategrey", aes(fill=Microbiota), outlier.shape=NA) +
	scale_fill_manual(values=c("black", "red")) +	
#	geom_jitter(alpha = 0.75, width=0.2, aes(color=RU)) +
	geom_jitter(alpha = 0.75, width=0.2, color="grey") +
#	stat_summary(fun.data = "mean_cl_boot", geom = "pointrange", colour = "white") +
#	scale_color_manual(values=c("darkred", "hotpink", "darkred", "hotpink", "darkred", "hotpink")) + 
	labs (title = "TAG", x = "Microbiota", y = "TAG µg / mg") +
	theme_bw() + 
	theme(legend.position="none") +
#	geom_text(aes(x = interaction(Microbiota, RU), y = 2.5, label = paste("n=", n, sep="")), data = summary_df2) +
	scale_x_discrete(NULL, guide="axis_nested")
p2

m1 <- lm(TAG_mg ~ Microbiota * RU, JHB)
Anova(m1, type="3")
myPairs <- pairs(emmeans(m1, ~ Microbiota * RU))
myPairs

write.csv(myPairs, file="TAG-Analysis-Alldata-elavGSTKR99DRNAi_pairs.csv", row.names=F, quote=F)
write.csv(as.data.frame(Anova(m1, type="3")), file="TAG-Analysis-Alldata-elavGSTKR99DRNAi_ANOVA.csv", row.names=T, quote=F)

#p3 <- p2 + ylim(0,23) +
#	geom_bracket(xmin = 1, xmax = 2, y.position = 17.5, label = "t = 6.20, p < 0.0001", label.size=3.2) +
#	geom_bracket(xmin = 1, xmax = 3, y.position = 20, label = "t = 6.41, p < 0.0001", label.size=3.2)+
#	geom_bracket(xmin = 2, xmax = 4, y.position = 22.5, label = "t = -4.89, p < 0.0001", label.size=3.2) +
#	geom_bracket(xmin = 3, xmax = 4, y.position = 17.5, label = "t = -5.07, p < 0.0001", label.size=3.2)
#p3

pdf("JHB_TAG_AD.pdf", h=3.5, w=4)
print(p2)
dev.off()
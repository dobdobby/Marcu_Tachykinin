rm(list=ls())

setwd("~/Dobslab Dropbox/MarcuDiana/DM47/feeding_experiment")
# set working directory, "" this is for character string that has text that is an input 
library(ggpubr)
library(car)
library(ggplot2)
library(emmeans)
library(readr)
library(multcompView)
library(dplyr)
library(Hmisc)
library(ggh4x)

getwd()
list.files()
read.csv("Feeding_analysis.csv")->Dianadata

Dianadata$RU <- as.factor(Dianadata$RU)
levels(Dianadata$RU) <- c("RU-", "RU+")

Dianadata$Condition <- factor(Dianadata$Condition, levels=c("Conv RNAi-", "Axenic RNAi-", "Conv RNAi+", "Axenic RNAi+"))	#changed this!

	#summarise n per condition
summary_df <- Dianadata %>%
  group_by(Condition) %>%
  summarise(n = n())

p1 <- ggplot(Dianadata,aes(x=Condition,y= average_prop_feeding, fill= Condition)) +
	geom_violin(size = 0.5, alpha = 1, col="slategrey") +
	stat_summary(fun = "median", geom = "crossbar", color = "white") +
	geom_jitter(col="grey", alpha = 0.75, width=0.2) +
#	stat_summary(fun.data = "mean_cl_boot", geom = "pointrange", colour = "white") +
	scale_fill_manual(values=c("black", "black", "royalblue", "royalblue")) + 
	labs (title = "Feeding rate", x = "Microbiota", y = "Proportion flies feeding") +
	theme_bw() + 
	theme(legend.position="none") +
	ylim(0,0.875) +
	geom_text(aes(x = Condition, y = 0.1, label = paste("n=", n, sep="")), data = summary_df)
p1

	#make RU and microbiota discrete variables
	#nested using the officially excellent ggh4x library
summary_df2 <- Dianadata %>%
  group_by(Microbes, RU) %>%
  summarise(n = n())		

set.seed(1984)
p2 <- ggplot(Dianadata,aes(x=interaction(Microbes, RU), y=average_prop_feeding)) +
	geom_boxplot(size = 0.5, alpha = 1, col="slategrey", aes(fill=Microbes), outliers=F) +
#	stat_summary(fun = "median", geom = "crossbar", color = "white") +
	geom_jitter(col="grey", alpha = 0.75, width=0.2) +
	scale_fill_manual(values=c("black", "royalblue")) + 
	labs (title = "Feeding rate", x = "Microbes", y = "Proportion flies feeding") +
	theme_bw() + 
	theme(legend.position="none") +
	geom_text(aes(x = interaction(Microbes, RU), y = 0.05, label = paste("n=", n, sep="")), data = summary_df2) +
	scale_x_discrete(NULL, guide="axis_nested")
p2

####Analysis
#binomial distribution - need to do a GLM - Converts distribution of response variable(proportion feeding) 
plot(density(Dianadata$average_prop_feeding))
m1 <- glm(average_prop_feeding ~Microbes*RU, data=Dianadata, family = "binomial")
summary(m1)



m1 <- glm(average_prop_feeding~Microbes*RU, data=Dianadata, family = "binomial")
summary(m1)
m2 <- update(m1, . ~ Microbes + RU)
summary(m2)

  #not significant but do we trust this? Try an orthogonal approach - transform your response variable.

Dianadata$average_prop_feeding_logit <- logit(Dianadata$average_prop_feeding)
m3 <- lm(average_prop_feeding_logit ~ Microbes * RU, Dianadata)
summary(m3)
Anova(m3, type="III")

TukeyHSD((m3))
Mypairs <- pairs(emmeans(m3, ~ Microbes * RU))
Mypairs
write.table(Mypairs, file="DM47_Mypairs.csv", sep=",", row.names=F, quote=F)

p3 <- p2 +
	ylim(0,1.2) +
	geom_bracket(xmin = 1, xmax = 2, y.position = 0.85, label = "t = -5.3, p < 0.0001", label.size=3.2) +
	geom_bracket(xmin = 1, xmax = 3, y.position = 1, label = "t = -3.0, p = 0.02", label.size=3.2) +
	geom_bracket(xmin = 1, xmax = 4, y.position = 1.15, label = "t = -4.9, p < 0.0001", label.size=3.2)
p3

pdf(file="DM47_feeding_AD.pdf", h=3, w=3)
print(p3)
dev.off()

##################
##	for BBSRC	##
##################

p4 <- ggplot(droplevels(subset(Dianadata, Microbes=="CV")),aes(x=RU, y=average_prop_feeding)) +
	geom_boxplot(size = 0.5, alpha = 1, col="slategrey", aes(fill=RU)) +
#	stat_summary(fun = "median", geom = "crossbar", color = "white") +
	geom_jitter(col="grey", alpha = 0.75, width=0.2) +
	scale_fill_manual(values=c("black", "red")) + 
	labs (title = "Feeding rate", x = "Microbes", y = "Proportion flies feeding") +
	theme_bw() + 
	theme(legend.position="none") #+
#	geom_text(aes(x = interaction(Microbes, RU), y = 0.05, label = paste("n=", n, sep="")), data = summary_df2) +
#	scale_x_discrete(NULL, guide="axis_nested")


pdf(file="DM47_feeding_AD_CVonly.pdf", h=2, w=2)
print(p4)
dev.off()
rm(list=ls())
setwd("~/Dobslab Dropbox/MarcuDiana/WoodMiriam/MW14")
getwd()
egg <- read.csv("EggLaying_data.csv")
library(ggplot2)
library(readr)
library(ggplot2)
library(multcompView)
library(dplyr)
library(Hmisc)
library(ggh4x)

	#summarise n per condition
summary_df <- egg %>%
  group_by(Condition) %>%
  summarise(n = n())

set.seed(1)
p1 <- ggplot(egg,aes(x=Condition,y=Eggs_per_fly, fill= Condition)) +
	geom_violin(size = 0.5, alpha = 1, col="slategrey") +
#	stat_summary(fun = "median", geom = "crossbar", color = "slategrey") +
	geom_jitter(col="grey", alpha = 0.75, width=0.2) +
	stat_summary(fun.data = "mean_cl_boot", geom = "pointrange", colour = "white") +
	scale_fill_manual(values=c("black", "black", "royalblue", "royalblue")) + 
	labs (title = "Fecundity", x = "Microbiota", y = "Eggs / fly / 24h") +
	theme_bw() + 
	theme(legend.position="none") +
	ylim(2.5,35) +
	geom_text(aes(x = Condition, y = 5, label = paste("n=", n, sep="")), data = summary_df)
p1

	#make RU and microbiota discrete variables
	#nested using the officially excellent ggh4x library
summary_df2 <- egg %>%
  group_by(Microbiome, RU) %>%
  summarise(n = n())		
p2 <- ggplot(egg,aes(x=interaction(Microbiome, RU), y=Eggs_per_fly)) +
	geom_violin(size = 0.5, alpha = 1, col="slategrey", aes(fill=Microbiome)) +
#	stat_summary(fun = "median", geom = "crossbar", color = "slategrey") +
	geom_jitter(col="grey", alpha = 0.75, width=0.2) +
	stat_summary(fun.data = "mean_cl_boot", geom = "pointrange", colour = "white") +
	scale_fill_manual(values=c("black", "royalblue")) + 
	labs (title = "Fecundity", x = "Microbiota", y = "Eggs / fly / 24h") +
	theme_bw() + 
	theme(legend.position="none") +
	geom_text(aes(x = interaction(Microbiome, RU), y = 5, label = paste("n=", n, sep="")), data = summary_df2) +
	scale_x_discrete(NULL, guide="axis_nested")
p2

plot(density(egg$Eggs_per_fly))

miriamstats <- lm(Eggs_per_fly ~ Microbiome*RU, data = egg)
summary(miriamstats)
  #let's check our assumptions
  #1) equivalent variance in each condition (residuals vs. fits)
plot(miriamstats)
  #2) normally distributed data
plot(density(egg$Eggs_per_fly))

myPairs <- pairs(emmeans(miriamstats, ~ Microbiome * RU))
myPairs

write.table(myPairs, file="DM47_tukeystats.csv", sep=",", row.names=F, quote=F)

p3 <- p2 +
	ylim(2.5,45) +
	geom_bracket(xmin = 1, xmax = 2, y.position = 33, label = "t = -6.0, p < 0.0001", label.size=3.2) +
	geom_bracket(xmin = 1, xmax = 3, y.position = 38, label = "t = -5.5, p < 0.0001", label.size=3.2) +
	geom_bracket(xmin = 1, xmax = 4, y.position = 43, label = "t = -7.7, p < 0.0001", label.size=3.2)
p3

pdf(file="DM47_eggs_AD.pdf", h=2, w=4)
print(p3)
dev.off()


##############
##	BBSRC	##
##############

p4 <- ggplot(droplevels(subset(egg, Microbiome=="Cv")),aes(x=RU, y=Eggs_per_fly)) +
	geom_boxplot(size = 0.5, alpha = 1, col="slategrey", aes(fill=RU)) +
#	stat_summary(fun = "median", geom = "crossbar", color = "slategrey") +
	geom_jitter(col="grey", alpha = 0.75, width=0.2) +
#	stat_summary(fun.data = "mean_cl_boot", geom = "pointrange", colour = "white") +
	scale_fill_manual(values=c("black", "red")) + 
	labs (title = "Fecundity", x = "Microbiota", y = "Eggs / fly / 24h") +
	theme_bw() + 
	theme(legend.position="none") #+
#	geom_text(aes(x = interaction(Microbiome, RU), y = 5, label = paste("n=", n, sep="")), data = summary_df2) +
#	scale_x_discrete(NULL, guide="axis_nested")

pdf(file="DM47_eggs_AD_CVonly.pdf", h=2, w=2)
print(p4)
dev.off()
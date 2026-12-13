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

#setwd("/Volumes/thirdeyesqueegee/Dobslab Dropbox/MastersStudents/KapoorAtharv/AK7")
#setwd("/Volumes/thirdeyesqueegee/Dobslab Dropbox/MastersStudents/KapoorAtharv/AK7")

d <- read.csv("031023_dilps235_AK.csv", stringsAsFactors=T)

str(d)
head(d)
tail(d)

d$NQM <- d$Normalized.Quantity.Mean

d$microbiota <- as.factor(d$microbiota)
d$microbiota <- factor(d$microbiota, levels=c("axenic", "ap", "lb"))
#levels(d$microbiota) <- c("Ax", "Ap", "Lb")

	#add a condition column
d$cond <- with(d, factor(paste(microbiota, RU)))
head(d)

d$dilp <- d$Target.Name
levels(d$dilp) <- c("dilp2", "dilp3", "dilp5")

qplot(y=NQM, 
	x=microbiota, 
	data=d, 
	geom=c("violin", "point"),
	facets=Target.Name~RU,
	log="y"
	)

	#drop the Lb
d <- droplevels(subset(d, microbiota!="lb"))

levels(d$microbiota) <- c("Ax", "Ap")

p1 <- ggplot(d, aes(x=interaction(microbiota, RU),y=NQM+1)) +	 
	stat_summary(fun.data = "mean_cl_boot", geom = "pointrange", aes(colour = microbiota), position=position_nudge(x = 0.1, y = 0)) +
	scale_color_manual(values=c("black", "red")) +
	labs (x = "", y = "target/Tub") +
	theme_bw() + 
	theme(legend.position="none") +
	scale_x_discrete(NULL, guide="axis_nested")
	
	p1

p2 <- p1 + geom_jitter(alpha = 0.75, 
				position=position_nudge(x = -0.1, y = 0), 
				aes(fill = RU),
				shape=21,
				colour="white") +
	scale_fill_manual(values=c("darkred", "hotpink", "darkred", "hotpink")) +
	coord_trans(y="log") +
	facet_grid(. ~ dilp) +
	ylim(1,19)
p2

pdf("AK7_dilp235-qPCR.pdf", h=2, w=4)
print(p2)
dev.off()

	#let's model the data
dilp2data <- droplevels(subset(d, dilp=="dilp2"))
dilp2 <- lm(log(NQM) ~ microbiota * RU, data=dilp2data)
Anova(dilp2, type="3")
dev.new()
par(mfrow=c(2,2))
plot(dilp2)
d2pairs <- pairs(emmeans(dilp2, ~ microbiota * RU))
d2pairs
d2pairs_RU <- pairs(emmeans(dilp2, ~ microbiota * RU), by="RU")
d2pairs_RU

dilp3data <- droplevels(subset(d, dilp=="dilp3"))
dilp3 <- lm(log(NQM) ~ microbiota * RU, data=dilp3data)
Anova(dilp3, type="3")
dev.new()
par(mfrow=c(2,2))
plot(dilp3)
d3pairs <- pairs(emmeans(dilp3, ~ microbiota * RU))
d3pairs
d3pairs_RU <- pairs(emmeans(dilp3, ~ microbiota * RU), by="RU")
d3pairs_RU


dilp5data <- droplevels(subset(d, dilp=="dilp5"))
dilp5 <- lm(log(NQM) ~ microbiota * RU, data=dilp5data)
Anova(dilp5, type="3")
dev.new()
par(mfrow=c(2,2))
plot(dilp5)
d5pairs <- pairs(emmeans(dilp5, ~ microbiota * RU))
d5pairs
d5pairs_RU <- pairs(emmeans(dilp5, ~ microbiota * RU), by="RU")
d5pairs_RU

pairs(emmeans(dilp2, ~ microbiota * RU), by="microbiota")
pairs(emmeans(dilp3, ~ microbiota * RU), by="microbiota")
pairs(emmeans(dilp5, ~ microbiota * RU), by="microbiota")

allDilpsModel <- lm(log(NQM) ~ dilp * microbiota * RU, d)
joint_tests(allDilpsModel, by="dilp")

em1 <- emmeans(allDilpsModel, ~ dilp * microbiota * RU)
pairs(em1, by="dilp")

write.csv(pairs(em1, by="dilp"), file="AK7_pairs.csv", row.names=F, quote=F)

##############
##	BBSRC	##
##############

d2 <- droplevels(subset(d, microbiota=="ap"))

p3 <- ggplot(d2, aes(x=RU,y=NQM+1)) +	 
	stat_summary(fun.data = "mean_cl_boot", geom = "pointrange", aes(colour = RU), position=position_nudge(x = 0.1, y = 0)) +
	scale_color_manual(values=c("black", "red")) +
	labs (title = "dilp expression", x = "", y = "target/Tub") +
	theme_bw() + 
	theme(legend.position="none")
	
	p3

p4 <- p3 + geom_point(alpha = 0.75, 
				position=position_nudge(x = -0.1, y = 0), 
				aes(fill = RU),
				shape=21,
				colour="white") +
	scale_fill_manual(values=c("black", "red")) +
	coord_trans(y="log") +
	facet_grid(dilp ~ .) +
	ylim(1,19) +
	labs(title="Dilp2GS/TkR99D-RNAi", x="RNAi")
p4


pdf("AK7_dilp235-qPCR_apOnly.pdf", h=4, w=2)
print(p4)
dev.off()

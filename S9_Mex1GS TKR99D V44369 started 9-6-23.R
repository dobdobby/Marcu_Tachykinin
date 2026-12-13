rm(list=ls())

#load packages
library(survival)
library(coxme)
library(car)
library(emmeans)
library(GGally)
library(survminer)

options(na.action="na.fail", contrasts=c("contr.sum", "contr.poly"))

if (!require("pacman")) install.packages("pacman")
pacman::p_load(survival, coxme, car, emmeans, GGally, survminer)

dd <- read.csv("Mex1GS TKR99D V44369 started 9-6-23.csv")
str(dd)
nrow(dd)

	#expand the dataframe
d <- dd[rep(rownames(dd), dd$count),]
str(d)
nrow(d)	#we now have a longer data frame

#add a "condition" variable
#compresses all your variables into one, for plotting
#for simplicity let's look just at nuclear and diet
d$cond <- with(d, paste(microbiota, RU))
d$cond <- as.factor(d$cond)

S <- with(d, Surv(day, event))
S
mySurv <- survfit(S ~ microbiota + RU, data=d)
p1 <- ggsurvplot_facet(mySurv, 
	facet.by="RU", 
	data=d, 
	size=0.25, 
	censor=F)
p2 <- p1 + 
	theme_bw() + 
	scale_color_manual(values=c("red","black"))# + 
#	theme(legend.position="none")
p2

myCols <- with(d, data.frame(cond=levels(cond), col=as.numeric(as.factor(levels(as.factor(cond))))))
all(levels(d$cond) == myCols$cond)

plot(survfit(S ~ d$cond), col=myCols$col, ylab="survival", xlab="time")	
legend("bottomleft", legend=myCols$cond, lty=1, col=myCols$col)

m1 <- coxph(S ~ microbiota * RU, data=d)
summary(m1)
Anova(m1, type="III")

pairs(emmeans(m1, ~ RU * microbiota), by="RU")

joint_tests(emmeans(m1, ~ RU * microbes), by="RU")

p4 <- emmip(m1, ~ microbes | RU, 
	CIs=T, 
	dotarg=list(col=c("black", "dodgerblue", "black", "dodgerblue")), 
	CIarg=list(col=c("black", "dodgerblue", "black", "dodgerblue")),
	ylab="Survival coefficient (-1*EMM) ± CI95",
	xlab="Microbiota")
p5 <- p4 + theme_bw() + ylim(c(0.75, -0.5)) + coord_flip()

#pdf(file="DM24_AD_interactionPlot.pdf", h=2, w=8)
#print(p5)
#dev.off()

pdf(file="mex_TkR99D-RNAi_kaplanMeier.pdf", h=2, w=8)
print(p2)
dev.off()

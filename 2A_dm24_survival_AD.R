rm(list=ls())

#load packages
library(survival)
library(coxme)
library(car)
library(emmeans)
library(GGally)
library(survminer)

options(na.action="na.fail", contrasts=c("contr.sum", "contr.poly"))

setwd("/Volumes/thirdeyesqueegee/Dobslab Dropbox/MarcuDiana/DM24")
setwd("~/Dobslab Dropbox/MarcuDiana/DM24")

#function to put JMP format survival data into R format
#NOTE - this may need tweaking for the particularities of your specific data
#the important things R needs:
#	(1) one row per fly.
#	(2) censors specified as 1 for event happening, 0 for censored
#you can get the data per day from Matt Piper's survival spreadsheet and write a function to make it per-fly
#if your data have columns named "time", "event" and "censor" this should work

jmp2r <- function(x){
  for(i in 1:nrow(x)){
    #		print(paste("Processing row", i))
    xx <- x[i,]
    if(xx$event[1] > 0){
      xxx <- matrix(rep(as.matrix(xx), xx[1,"event"]), ncol=ncol(xx), byrow=T)
      if(exists("a")){a <- rbind(a, xxx)}else{(a <- xxx)}
    }
  }
  a <- as.data.frame(a)
  for(i in 1:ncol(a)){
    colnames(a)[i] <- colnames(x)[i]
    if(class(a[,i]) != class(x[,i])) {a[,i] <- as.character(a[,i]); class(a[,i]) <- class(x[,i])}
  }	
  
  a$censor <- ifelse(a$censor==0, 1, 0)
  a <- a[,!colnames(a) %in% c("count", "deathIsZero_censorIsOne", "event")]
  
  a
}

dd <- read.csv("dm24_survival.csv")
str(dd)
nrow(dd)

#now run the function
d <- jmp2r(dd)
str(d)
nrow(d)	#we now have a longer data frame


#add a "condition" variable
#compresses all your variables into one, for plotting
#for simplicity let's look just at nuclear and diet
d$cond <- with(d, paste(microbes, RU))
d$cond <- as.factor(d$cond)
table(d$cond)

S <- with(d, Surv(time, censor))
S
mySurv <- survfit(S ~ microbes + RU, data=d)
p1 <- ggsurvplot_facet(mySurv, 
	facet.by="RU", 
	data=d, 
	size=0.25, 
	censor=F)
p2 <- p1 + 
	theme_bw() + 
	scale_color_manual(values=c("black","dodgerblue")) + 
	scale_fill_manual(values=c("black","dodgerblue")) + 
	theme(legend.position="none")
#p3 <- ggsurv

myCols <- with(d, data.frame(cond=levels(cond), col=as.numeric(as.factor(levels(as.factor(cond))))))
all(levels(d$cond) == myCols$cond)

plot(survfit(S ~ d$cond), col=myCols$col, ylab="survival", xlab="time")	
legend("bottomleft", legend=myCols$cond, lty=1, col=myCols$col)

m1 <- coxph(S ~ microbes * RU, data=d)
summary(m1)
Anova(m1, type="III")

pairs(emmeans(m1, ~ RU * microbes), by="RU")
pairs(emmeans(m1, ~ RU * microbes))

joint_tests(emmeans(m1, ~ RU * microbes), by="RU")

p4 <- emmip(m1, ~ microbes | RU, 
	CIs=T, 
	dotarg=list(col=c("black", "dodgerblue", "black", "dodgerblue")), 
	CIarg=list(col=c("black", "dodgerblue", "black", "dodgerblue")),
	ylab="Survival coefficient (-1*EMM) ± CI95",
	xlab="Microbiota")
p5 <- p4 + theme_bw() + ylim(c(0.75, -0.5)) + coord_flip()

pdf(file="DM24_AD_interactionPlot.pdf", h=2, w=8)
print(p5)
dev.off()

pdf(file="DM24_AD_kaplanMeier.pdf", h=2, w=8)
print(p2)
dev.off()

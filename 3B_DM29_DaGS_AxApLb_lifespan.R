rm(list=ls())
#setwd("~/Dobslab Dropbox/MarcuDiana/DM29")
#setwd("/Volumes/thirdeyesqueegee/Dobslab Dropbox/MarcuDiana/DM29")


library(survival)
library(coxme)
library(car)
library(emmeans)
library(GGally)
library(survminer)

options(na.action="na.fail", contrasts=c("contr.sum", "contr.poly"))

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

dd <- read.csv("dm29_survival.csv")
str(dd)
nrow(dd)

#now run the function
d <- jmp2r(dd)
str(d)
nrow(d)	#we now have a longer data frame


#add a "condition" variable
#compresses all your variables into one, for plotting
#for simplicity let's look just at nuclear and diet
d$cond <- with(d, paste(Microbes, RU))
d$cond <- as.factor(d$cond)
d$Microbes <- factor(d$Microbes, levels=c("Ax", "Lb", "Ap"))
d$RU <- factor(d$RU, levels=c("-", "+"))

S <- with(d, Surv(time, censor))
S
mySurvFit <- survfit(S ~ Microbes + RU, d)

p1 <- ggsurvplot_facet(mySurvFit, 
	facet.by="Microbes", 
	data=d, 
	size=0.25, 
	censor=F,
	ncol=1)
p2 <- p1 + theme_bw() + 
	scale_color_manual(values=c("darkred", "hotpink")) + 
	scale_fill_manual(values=c("black","purple", "red")) + 
	theme(legend.position="none")
p2

myCols <- with(d, data.frame(cond=levels(cond), col=as.numeric(as.factor(levels(as.factor(cond))))))
all(levels(d$cond) == myCols$cond)

plot(survfit(S ~ d$cond), col=myCols$col, ylab="survival", xlab="days")	
legend("bottomleft", legend=myCols$cond, lty=1, col=myCols$col)

m1 <- coxph(S ~ Microbes * RU, data=d)
summary(m1)
Anova(m1, type="III")


p3 <- emmip(m1, ~ RU | Microbes, CIs=T, 
	dotarg=list(col=c("darkred", "hotpink", "darkred", "hotpink", "darkred", "hotpink")), 
	CIarg=list(col=c("darkred", "hotpink", "darkred", "hotpink", "darkred", "hotpink")))
p4 <- p3 + theme_bw() +
	facet_grid(. ~ Microbes) + ylim(c(0.75, -0.5)) + xlab("RU486 / RNAi") + ylab("Survival coefficient (−1*EMM) ± CI95")

pairs(emmeans(m1, ~ Microbes * RU), by="Microbes")
pairs(emmeans(m1, ~ Microbes * RU))

joint_tests(m1, by="Microbes")

pdf("DM29_AD_interaction.pdf", h=4, w=4)
print(p4)
dev.off()

pdf("DM29_AD_KaplanMeier.pdf", h=4, w=4)
print(p2)
dev.off()

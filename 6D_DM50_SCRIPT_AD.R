rm(list=ls())

#load packages
library(survival)
library(coxme)
library(car)
library(emmeans)
library(dplyr)
library(GGally)
library(survminer)
library(emmeans)


setwd("~/Dobslab Dropbox/MarcuDiana/DM50")
#function to put JMP format survival data into R format
#NOTE - this may need tweaking for the particularities of your specific data
#the important things R needs:
#	(1) one row per fly.
#	(2) censors specified as 1 for event happening, 0 for censored
#you can get the data per day from Matt Piper's survival spreadsheet and write a function to make it per-fly
#if your data have columns named "time", "event" and "censor" this should work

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

dd3 <- read.csv("DM50_merged.csv")
str(dd3)
nrow(dd3)


#now run the function
d3 <- jmp2r(dd3)
str(d3)
nrow(d3)	#we now have a longer data frame


#add a "condition" variable
#compresses all your variables into one, for plotting
#for simplicity let's look just at nuclear and diet
d3$cond <- with(d3, paste(microbes, rnai))
d3$cond <- as.factor(d3$cond)

d3 <- droplevels(subset(d3, microbes!="Lb"))
table(d3$cond)

S <- with(d3, Surv(time, censor))
S
survfit(S ~ d3$cond)
mySurvFit <- survfit(S ~ microbes + rnai, data=d3)

#ggsurvplot(mySurvFit)
p1 <- ggsurvplot_facet(mySurvFit, 
                       facet.by="rnai", 
                       data=d3, 
                       size=0.25, 
                       censor=F,
                       ncol=1, 
                       xlim=c(0,100))
p2 <- p1 + theme_bw() + 
  scale_color_manual(values=c("red","black")) + 
  scale_fill_manual(values=c("red","black")) + 
  theme(legend.position="none") 
p2

pdf("DM50_KaplanMeier_AD.pdf", h=4, w=2)
print(p2)
dev.off()

d3$microbes <- with(d4, factor(microbes, rev(levels(microbes))))

m1 <- coxph(S ~ microbes * rnai, data=d3)
summary(m1)
Anova(m1, type="III")

emmip(m1, ~ microbes | rnai, CIs=T)
pairs(emmeans(m1, ~ microbes * rnai), by="rnai")

p4 <- emmip(m1, ~ microbes | rnai, 
            CIs=T, 
            dotarg=list(col=c("red", "black", "red", "black")), 
			CIarg=list(col=c("red", "black", "red", "black"))
            )
p4
p5 <- p4 + 
	theme_bw() + 
#	coord_flip() + 
	ylim(0.75, -0.5) +
	facet_wrap(. ~ rnai, ncol=1)
p5 

pdf("DM50_interaction.pdf", h=4, w=2)
print(p5)
dev.off()


##############
##	just Ap	##
##############

d4 <- droplevels(subset(d3, microbes=="Ap"))
S4 <- S[d3$microbes=="Ap"]
d4$rnai <- factor(d4$rnai, levels=rev(unique(d4$rnai)))
mysurv2 <- survfit(S4 ~ rnai, d4)
p0 <- ggsurvplot(mysurv2, ggtheme = theme_bw(), palette=c(1,2,4), title="DM50", legend="none", lwd=0.5, xlim=c(0, 90))
m2 <- coxph(S4 ~ rnai, d4)
summary(m2)

pdf(h=2, w=4, "DM50_apOnly.pdf")
print(p0)
dev.off()

######################################
##	for exemplar power calculation	##
######################################

d3.1 <- subset(d3, censor==1)
aggregate(time ~ rnai * microbes, d3.1, mean)
aggregate(time ~ rnai * microbes, d3.1, sd)
aggregate(time ~ rnai * microbes, d3.1, length)
rm(list=ls())
#setwd("~/Dobslab Dropbox/MarcuDiana/DM73")
library(ggplot2)
library(survival)
library(GGally)
library(survminer)
library(emmeans)
library(car)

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

dd1 <- read.csv("dm73.csv")

str(dd1)
nrow(dd1)

d1 <- jmp2r(dd1)
str(d1)
nrow(d1)

d1$Genotype <- as.factor(d1$Genotype)
lvls <- levels(d1$Genotype)
lvls
d1$Genotype <- factor(d1$Genotype, levels=c(
	lvls[8],
	lvls[1],
	lvls[2],
	lvls[3],
	lvls[4],
	lvls[7],
	lvls[5],
	lvls[6]
	))


levels(d1$Genotype)
rm(lvls)

d1$Microbes <- as.factor(d1$Microbes)
levels(d1$Microbes)
d1$Microbes <- factor(d1$Microbes, levels=c("Ap", "Ax"))

d1$cond <- with(d1, paste(Microbes, Genotype))
d1$cond <- as.factor(d1$cond)
table(d1$cond)

d1$voila <- ifelse(grepl("Voila", d1$Genotype), "+", "-")
d1$chat <- ifelse(grepl("Chat", d1$Genotype), "+", "-")
d1$RNAi <- ifelse(grepl("RNAi", d1$Genotype), "+", "-")

S <- with(d1, Surv(time, censor))
S
mySurvFit <- survfit(S ~ Microbes + Genotype, data=d1)
#ggsurvplot(mySurvFit)
p1 <- ggsurvplot_facet(mySurvFit, 
                       facet.by="Genotype", 
                       data=d1, 
                       size=0.5, 
                       censor=F,
                       ncol=2, 
                       xlim=c(0,100))
p2 <- p1 + theme_bw() + 
  scale_color_manual(values=c("black","red")) + 
  scale_fill_manual(values=c("black","red")) + 
  theme(legend.position="none")
p2

pdf(file="DM73_AD.pdf", h=4, w=4)
print(p2)
dev.off()




m1 <- coxph(S ~ Microbes * Genotype, data=d1)
summary(m1)
Anova (m1, type="III")

pairs(emmeans(m1, ~ Microbes * Genotype), by="Genotype")
joint_tests(m1, by="Genotype")

p4 <- emmip(m1, ~ Microbes | Genotype, 
            CIs=T, 
            dotarg=list(col=rep(c("red", "black"), 8)), 
           CIarg=list(col=rep(c("red", "black"), 8))
            )
p4
p5 <- p4 + 
	theme_bw() + 
#	coord_flip() + 
	ylim(1.1, -1.1) +
	facet_wrap(Genotype ~ ., ncol=2)
p5 

pdf(file="DM73_interaction.pdf", h=4, w=4)
print(p5)
dev.off()

myPairs <- joint_tests(m1, by="Genotype")
myPairs
joint_tests(m1, by="Microbes")

write.table(myPairs, file="DM73_myPairs.csv", sep=",", row.names=F, quote=F)

m2 <- coxph(S ~ Microbes * voila * chat * RNAi, data=d1)
Anova(m2, type="III")
joint_tests(m2, by="chat")

p6 <- emmip(m2, ~ Microbes | chat | voila | RNAi, 
            CIs=T, 
            dotarg=list(col=rep(c("red", "black"), 8)), 
           CIarg=list(col=rep(c("red", "black"), 8))
            )
p6

nrow(d1)
d2 <- droplevels(subset(d1, !Genotype %in% c("wD-20", ";;Chat-Gal80")))
nrow(d2)

S2 <- with(d2, Surv(time, censor))
head(S2)

m3 <- coxph(S2 ~ Microbes * Genotype, d2)
Anova(m3, type="III")
pairs(emmeans(m3, ~ Microbes * Genotype), by="Genotype")

write.csv(d1, "DM73_output.csv", quote=F, row.names=F)

##########################
##	subset for BBSRC		##
##########################

d3 <- subset(d1, Microbes == "Ap")
d3 <- droplevels(subset(d3, Genotype %in% levels(Genotype)[c(3,5,7)]))
nrow(d3)
S3 <- with(d3, Surv(time, censor))
survfit3 <- survfit(S3 ~ Genotype, d3)
p3 <- ggsurvplot(survfit3, ggtheme = theme_bw(), palette=c(1,4,2), title="DM73", lwd=0.5, xlim=c(0, 90), legend="none")

m4 <- coxph(S3 ~ Genotype, d3)
m4
pairs(emmeans(m4, ~ Genotype))


pdf(h=2, w=4, "DM73_apOnly.pdf")
print(p3)
dev.off()
rm(list=ls())
setwd("~/Dobslab Dropbox/MarcuDiana/DM64/lifespan")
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

dd1 <- read.csv("R57C10_merged.csv")

str(dd1)
nrow(dd1)

d1 <- jmp2r(dd1)
str(d1)
nrow(d1)

d1$Microbes <- as.factor(d1$Microbes)
levels(d1$Microbes)
levels(d1$Microbes) <- c("Ap", "Ax")
d1$Microbes <- with(d1, factor(Microbes, levels=rev(levels(Microbes))))

#d1$cond <- with(d1, paste(Microbes, Genotype))
#d1$cond <- as.factor(d1$cond)

S <- with(d1, Surv(time, censor))
S
mySurvFit <- survfit(S ~ Microbes + Genotype, data=d1)
#ggsurvplot(mySurvFit)
p1 <- ggsurvplot_facet(mySurvFit, 
                       facet.by="Genotype", 
                       data=d1, 
                       size=0.5, 
                       censor=F,
                       ncol=1, 
                       xlim=c(0,100))
p2 <- p1 + theme_bw() + 
  scale_color_manual(values=c("black","red")) + 
  scale_fill_manual(values=c("black","red")) + 
  theme(legend.position="none") 
p2  

pdf("DM64_KM_AD.pdf", h=4, w=4)
print(p2)
dev.off()

#d1$Microbes <- with(d1, factor(Microbes, levels=rev(levels(Microbes))))
m1 <- coxph(S ~ Microbes * Genotype, data=d1)
summary(m1)
Anova (m1, type="III")

pairs(emmeans(m1, ~ Microbes * Genotype), by="Genotype")
pairs(emmeans(m1, ~ Microbes * Genotype))

p4 <- emmip(m1, ~ Microbes | Genotype, 
            CIs=T, 
            dotarg=list(col=c("black", "red", "black", "red", "black", "red")), 
            CIarg=list(col=c("black", "red", "black", "red", "black", "red")))
p5 <- p4 + theme_bw()  +
	facet_wrap(Genotype ~ ., ncol=3) +
  ylim(1.2, -0.75)
p5

pdf("DM64_interaction_AD.pdf", h=4, w=4)
print(p5)
dev.off()

write.table(myPairs, file="DM64_myPairs.csv", sep=",", row.names=F, quote=F)

myPairs <- joint_tests(m1, by="Genotype")
joint_tests(m1, by="Microbes")

write.csv(d1, "DM64_output.csv", row.names=F, quote=F)
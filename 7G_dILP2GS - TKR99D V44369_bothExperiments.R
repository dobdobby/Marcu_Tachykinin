	#TK is required for microbiota to modulate lifespan
	#FOXO is required for TK to modulate lifespan
	#but FOXO is not required for microbiota to modulate lifespan
	#dafuk?

rm(list=ls())
setwd("/Volumes/thirdeyesqueegee/Dobslab Dropbox/SanninoDave/Lifespan experiments")
library(car)
library(survival)
library(GGally)
library(survminer)
library(emmeans)
library(coxme)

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

d1 <- read.csv("dILP2GS - TKR99D V44369 1 3-22-23_longFormat.csv")
d1$experiment <- 1
d2 <- read.csv("dILP2GS - TKR99D V44369 2 4-12-23_longFormat.csv")
d2$experiment <- 2

dd1 <- rbind(d1, d2)

rm(d1, d2)

str(dd1)
nrow(dd1)

d1 <- jmp2r(dd1)
str(d1)
nrow(d1)

d1$microbiota <- factor(d1$microbiota, levels=c("ax", "ap"))
levels(d1$microbiota) <- c("Ax", "Ap")
d1$RU <- as.factor(d1$RU)
levels(d1$RU) <- c("-RU", "+RU")
d1$cond <- with(d1, paste(microbiota, RU))
d1$cond <- as.factor(d1$cond)
d1$experiment <- as.factor(d1$experiment)

S <- with(d1, Surv(day, censor))
S
mySurvFit <- survfit(S ~ microbiota + RU, data=d1)
ggsurvplot(mySurvFit)
p1 <- ggsurvplot_facet(mySurvFit, 
                       facet.by=c("RU"), 
                       data=d1, 
                       size=0.25, 
                       censor=F,
                       ncol=1, 
                       xlim=c(0,100))
p2 <- p1 + theme_bw() + 
  scale_color_manual(values=c("black","red")) + 
  scale_fill_manual(values=c("black","red")) + 
  theme(legend.position="none") 
p2

pdf("Dilp2GS-TkR99D-RNAi_KaplanMeier.pdf", h = 2, w = 2) 
print(p2)
dev.off()

m0 <- coxme(S ~ microbiota * RU + (1|experiment), data=d1)
summary(m0)
Anova(m0, type="III")

#m1 <- coxph(S ~ microbiota * RU + as.factor(experiment), data=d1)
#summary(m1)
#Anova (m1, type="III")

emmip(m0, ~ microbiota | RU, CIs=T)
pairs(emmeans(m0, ~ microbiota * RU))

write.csv(pairs(emmeans(m0, ~ microbiota * RU)), file="dILP2GS - TKR99D V44369_bothExperiments-pairs.csv", row.names=F, quote=F)

pairs(emmeans(m0, ~ microbiota * RU), by=c("RU"))
pairs(emmeans(m0, ~ microbiota * RU), by=c("microbiota"))
	#interesting!


p4 <- emmip(m0, ~ microbiota | RU, 
            CIs=T, 
            dotarg=list(col=c("black", "red", "black", "red")), 
            CIarg=list(col=c("black", "red", "black", "red")))
p5 <- p4 + theme_bw() + facet_wrap(RU ~ ., ncol=1) + ylim(1, -0.75) + xlab("Microbiota") + ylab("Survival coefficient (-1*EMM) ± CI95") + xlab(NULL)
p5

pdf("Dilp2GS-TkR99D-RNAi_interaction.pdf", h = 2, w = 2)
print(p5)
dev.off()

p6 <- emmip(m0, ~ RU | microbiota, 
            CIs=T, 
            dotarg=list(col=c("black", "black", "red", "red")), 
            CIarg=list(col=c("black", "black", "red", "red")))
p7 <- p6 + theme_bw() + facet_wrap(microbiota ~ ., ncol=2) + ylim(1, -0.75) + xlab("RU") + ylab("Survival coefficient (-1*EMM) ± CI95")
p7

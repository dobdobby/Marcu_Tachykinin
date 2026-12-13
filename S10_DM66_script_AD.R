setwd("~/Dobslab Dropbox/MarcuDiana/DM66")
library(car)
library(survival)
library(GGally)
library(survminer)
library(emmeans)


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

dd1 <- read.csv("dm66_lifespan.csv")

str(dd1)
nrow(dd1)

d1 <- jmp2r(dd1)
str(d1)
nrow(d1)


d1$cond <- with(d1, paste(Microbes, RNAi))
d1$cond <- as.factor(d1$cond)

d1$Microbes <- as.factor(d1$Microbes)
d1$Microbes <- with(d1, factor(Microbes, levels=rev(levels(Microbes))))

S <- with(d1, Surv(time, censor))
S
mySurvFit <- survfit(S ~ Microbes + RNAi, data=d1)
#ggsurvplot(mySurvFit)
p1 <- ggsurvplot_facet(mySurvFit, 
                       facet.by="RNAi", 
                       data=d1, 
                       size=0.5, 
                       censor=F,
                       ncol=2, 
                       xlim=c(0,100))
p2 <- p1 + theme_bw() + 
  scale_color_manual(values=c("black","red")) + 
  scale_fill_manual(values=c("black","red"))# + 
#  theme(legend.position="none")
p2

pdf("DM66_AD_S106-AkhR-RNAi_KaplanMeier.pdf", h=2, w=8) 
print(p2)
dev.off()

m1 <- coxph(S ~ Microbes * RNAi, data=d1)
summary(m1)
Anova (m1, type="III")

emmip(m1, ~ Microbes | RNAi, CIs=T)
pairs(emmeans(m1, ~ Microbes * RNAi)) 

pairs(emmeans(m1, ~ Microbes * RNAi), by=c("RNAi"))
	#interesting!

p4 <- emmip(m1, ~ Microbes | RNAi, 
            CIs=T, 
            dotarg=list(col=c("black", "red", "black", "red")), 
            CIarg=list(col=c("black", "red", "black", "red")))
p5 <- p4 + theme_bw() + facet_wrap(RNAi ~ ., ncol=2) + ylim(1, -1.05) + xlab(NULL)
p5

pdf("DM66_AD_S106-AkhR-RNAi_interaction.pdf", h = 2, w = 8)
print(p5)
dev.off()
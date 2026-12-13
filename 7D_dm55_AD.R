rm(list=ls())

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

dd1 <- read.csv("dm55_lifespan.csv")

str(dd1)
nrow(dd1)

d1 <- jmp2r(dd1)
str(d1)
nrow(d1)

str(d1)
d1$rnai <- as.factor(d1$rnai)
levels(d1$rnai) <- c("-RU", "+RU")
colnames(d1)[3] <- "RU"

d1$cond <- with(d1, paste(microbes, RU))
d1$cond <- as.factor(d1$cond)

d1$microbes <- as.factor(d1$microbes)
d1$microbes <- factor(d1$microbes, levels=c("Ax", "Ap"))

d1 <- droplevels(subset(d1, microbes!="Lb"))

S <- with(d1, Surv(time, censor))
S
survfit(S ~ d1$cond)
mySurvFit <- survfit(S ~ microbes + RU, data=d1)
plot(mySurvFit)
p1 <- ggsurvplot_facet(mySurvFit, 
                       facet.by="RU", 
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

pdf("dm55_D2GS-Rpr_AD.pdf", h=2, w=2)
print(p2)
dev.off()

m1 <- coxph(S ~ microbes * RU, data=d1)
summary(m1)
Anova (m1, type="III")


emmip(m1, ~ microbes | RU, CIs=T)

p2 <- emmip(m1, ~ microbes | RU, 
		CIs=T,
		dotarg=list(col=rep(c("black", "red"), 2)),
		CIarg=list(col=rep(c("black", "red"), 2))
		) + 
		theme_bw() +
		ylim(1, -0.5) +
		facet_wrap(. ~ RU, ncol=1) +
		xlab(NULL)
p2		

pdf("dm55_D2GS-Rpr_AD-interaction.pdf", h=2, w=2)
print(p2)
dev.off()

em1 <- emmeans(m1, ~ microbes * RU, CIs=T)
pairs(em1)

write.csv(pairs(em1), file="dm55_D2GS-Rpr_AD-pairs.csv", row.names=F, quote=F)
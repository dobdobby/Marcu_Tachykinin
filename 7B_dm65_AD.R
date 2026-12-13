	#TK is required for microbiota to modulate lifespan
	#FOXO is required for TK to modulate lifespan
	#but FOXO is not required for microbiota to modulate lifespan
	#dafuk?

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

dd1 <- read.csv("foxo.csv")

str(dd1)
nrow(dd1)

d1 <- jmp2r(dd1)
str(d1)
nrow(d1)

d1$Genotype <- as.factor(d1$Genotype)
levels(d1$Genotype)
levels(d1$Genotype) <- c("WT", "dFoxOΔ")

d1$Tk.RNAi <- as.factor(d1$Tk.RNAi)
levels(d1$Tk.RNAi)
levels(d1$Tk.RNAi) <- c("RU-", "RU+")

d1$Microbes
levels(as.factor(d1$Microbes))
d1$Microbes <- factor(d1$Microbes, levels=c("AX", "AP"))
levels(d1$Microbes)
levels(d1$Microbes) <- c("Ax", "Ap")

d1$cond <- with(d1, paste(Genotype, Microbes, Tk.RNAi))
d1$cond <- as.factor(d1$cond)
table(d1$cond)

S <- with(d1, Surv(time, censor))
S
mySurvFit <- survfit(S ~ Microbes + Genotype + Tk.RNAi, data=d1)
#ggsurvplot(mySurvFit)
p1 <- ggsurvplot_facet(mySurvFit, 
                       facet.by=c("Genotype", "Tk.RNAi"), 
                       data=d1, 
                       size=0.25, 
                       censor=F,
                       ncol=1, 
                       xlim=c(0,100),
                       ylab="Survival")
p2 <- p1 + theme_bw() + 
  scale_color_manual(values=c("red","black")) + 
  scale_fill_manual(values=c("red","black")) + 
  theme(legend.position="none") 
p2

dev.new()
p3 <- ggsurvplot_facet(mySurvFit, 
                       facet.by=c("Genotype", "Microbes"), 
                       data=d1, 
                       size=0.25, 
                       censor=F,
                       ncol=1, 
                       xlim=c(0,100),
                       ylab="Survival")
p4 <- p3 + theme_bw() + 
  scale_color_manual(values=c("darkred","hotpink")) + 
  scale_fill_manual(values=c("darkred","hotpink")) + 
  theme(legend.position="none") 
p4
	#consistent with the idea that responsive insulin signalling requires microbes, not the other way...



pdf("DM65_foxoXTkXmicrobes_kaplanMeier.pdf", h = 2, w = 4) 
print(p2)
dev.off()

m1 <- coxph(S ~ Microbes * Genotype * Tk.RNAi, data=d1)
summary(m1)
Anova (m1, type="III")

dev.new()
p5 <- emmip(m1, ~ Microbes | Genotype | Tk.RNAi, 
		CIs=T,
		dotarg=list(col=rep(c("black", "red"), 4)),
		CIarg=list(col=rep(c("black", "red"), 4))
		) + 
		theme_bw() +
		ylim(1, -1)

pdf("DM65_foxoXTkXmicrobes_interaction.pdf", h = 2, w = 4) 
print(p5)
dev.off()

dev.new()
emmip(m1, ~ Tk.RNAi | Genotype | Microbes, CIs=T) + theme_bw()

	#Microbiota requires Tk
	#Tk requires dFoxo
	#but dFoxO not required for Microbiota
	#and dFoxO is required for Tk RNAi to block effect of microbiota

emm <- emmip(m1, ~ Microbes | Genotype, CIs=T)
emm1 <- emmeans(m1, ~ Microbes * Genotype * Tk.RNAi)
pairs(emm1)
write.csv(as.data.frame(pairs(emm1)), file="DM65_mypairs_all.csv", row.names=F)

pairs(emm1, by=c("Genotype", "Tk.RNAi"))

pairs(emm1, by=c("Genotype", "Microbes"))
	#interesting!

pairs(emm1)
pairs(emm1, by=c("Genotype", "Microbes"))
pairs(emm1, by=c("Genotype", "Tk.RNAi"))

joint_tests(m1, by="Genotype")
joint_tests(m1, by="Microbes")

joint_tests(m1, by="Tk.RNAi")

joint_tests(m1, by=c("Tk.RNAi", "Genotype"))

##############
##	BBSRC	##
##############

d2 <- droplevels(subset(d1, Microbes=="Ap"))
sf2 <- survfit(Surv(time, censor) ~ Genotype + Tk.RNAi, data=d2)

p4 <- ggsurvplot_facet(sf2, 
                       facet.by=c("Genotype"), 
                       data=d2, 
                       size=0.25, 
                       censor=F,
                       ncol=2, 
                       xlim=c(0,100),
                       ylab="Survival")
p5 <- p4 + theme_bw() + 
  scale_color_manual(values=c("black","red")) + 
  scale_fill_manual(values=c("black","red")) #+ 
#  theme(legend.position="none") 
p5

pdf("DM65_foxoXTk_interaction.pdf", h = 2, w = 8) 
print(p5)
dev.off()
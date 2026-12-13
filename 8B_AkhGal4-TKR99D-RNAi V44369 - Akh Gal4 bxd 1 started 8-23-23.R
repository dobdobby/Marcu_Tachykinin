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

dd1 <- read.csv("TKR99D V44369 - Akh Gal4 bxd 1 started 8-23-23_longFormat.csv")
dd1$experiment <- 1


#dd1 <- rbind(d1, d2)

#rm(d1, d2)

#str(dd1)
#nrow(dd1)

d1 <- jmp2r(dd1)
str(d1)
nrow(d1)

d1$geno <- as.factor(d1$geno)
d1$geno <- factor(
				d1$geno, 
				levels=levels(d1$geno)[c(1,3,2)]
				)

d1$cond <- with(d1, paste(microbiota, geno))
d1$cond <- as.factor(d1$cond)
table(d1$cond)

d1$geno <- with(d1, factor(geno, levels=levels(geno)[c(1,3,2)]))

levels(d1$geno) <- c("Akh-Gal4", "Akh-Gal4/UAS-TkR99D-RNAi", "UAS-TkR99D-RNAi")
d1$microbiota <- as.factor(d1$microbiota)
levels(d1$microbiota) <- c("Ap", "Ax")
d1$microbiota <- with(d1, factor(microbiota, levels=rev(levels(microbiota))))


S <- with(d1, Surv(time, censor))
S
mySurvFit <- survfit(S ~ microbiota + geno, data=d1)
ggsurvplot(mySurvFit)
p1 <- ggsurvplot_facet(mySurvFit, 
                       facet.by=c("geno"), 
                       data=d1, 
                       size=0.25, 
                       censor=F,
                       ncol=1, 
                       xlim=c(0,100))
p2 <- p1 + theme_bw() + 
  scale_color_manual(values=c("red","black")) + 
  scale_fill_manual(values=c("red","black")) + 
  theme(legend.position="none") 
p2

pdf("AkhGal4-TkR99D-RNAi_KaplanMeier.pdf", h = 4, w = 4) 
print(p2)
dev.off()

m1 <- coxph(S ~ microbiota * geno, data=d1)
summary(m1)
Anova (m1, type="III")

emmip(m1, ~ microbiota | geno, CIs=T)
pairs(emmeans(m1, ~ microbiota * geno))

write.csv(pairs(emmeans(m1, ~ microbiota * geno)), file="AkhGal4-TkR99D-RNAi_pairs.csv", row.names=F, quote=F)

pairs(emmeans(m1, ~ microbiota * geno), by=c("geno"))
	#interesting!

p4 <- emmip(m1, ~ microbiota | geno, 
            CIs=T, 
            dotarg=list(col=c("red", "black", "red", "black", "red", "black")), 
            CIarg=list(col=c("red", "black", "red", "black", "red", "black")))
p5 <- p4 + theme_bw() + facet_wrap(geno ~ ., ncol=3) + ylim(1, -1)
p5

pdf("AkhGal4-TkR99D-RNAi_interaction_byGeno.pdf", h = 2, w = 4)
print(p5)
dev.off()

pairs(emmeans(m1, ~ microbiota * geno), by=c("microbiota"))
p6 <- emmip(m1, ~ geno | microbiota, 
            CIs=T, 
            dotarg=list(col=rep(c("red", "black"), each=3)), 
            CIarg=list(col=rep(c("red", "black"), each=3)))
p7 <- p6 + theme_bw() + facet_wrap(microbiota ~ ., ncol=2) + ylim(1, -1)
p7

pdf("AkhGal4-TkR99D-RNAi_interaction_byMicrobiota.pdf", h = 2, w = 4)
print(p7)
dev.off()
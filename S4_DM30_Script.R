rm(list=ls())

#load packages
library(survival)
library(coxme)
library(car)
library(emmeans)
library(GGally)
library(survminer)


setwd("~/Dobslab Dropbox/MarcuDiana/DM30")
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

dd <- read.csv("DM30.csv")
str(dd)
nrow(dd)

#now run the function
d <- jmp2r(dd)
str(d)
nrow(d)	#we now have a longer data frame


#add a "condition" variable
#compresses all your variables into one, for plotting
#for simplicity let's look just at nuclear and diet
d$cond <- with(d, paste(RU))
d$cond <- as.factor(d$cond)

S <- with(d, Surv(time, censor))
S
survfit(S ~ d$cond)

mySurvFit <- survfit(S ~ RU, data=d)

myCols <- with(d, data.frame(cond=levels(cond), col=as.numeric(as.factor(levels(as.factor(cond))))))
all(levels(d$cond) == myCols$cond)

myCols <- with(d, data.frame(cond=levels(cond), col=as.numeric(as.factor(levels(as.factor(cond))))))
all(levels(d$cond) == myCols$cond)

plot(survfit(S ~ d$cond), col=myCols$col, ylab="survival", xlab="time")	
legend("bottomleft", legend=myCols$cond, lty=1, col=myCols$col)

m1 <- coxph(S ~ RU, data=d)
summary(m1)
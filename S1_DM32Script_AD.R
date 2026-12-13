library(ggplot2)

getwd()
setwd("~/Dobslab Dropbox/MarcuDiana/DM32")
read.csv("021121_dm_burs2analysis.csv")->dd

levels(dd$Grouping) <- c("Ax", "Cv")
colnames(dd) <- c("samp", "cond", "Expr")

ting <- ggplot(dd, aes(x=cond,y=Expr, fill= cond)) +
	geom_violin(size = 0.5, alpha = 1, col="slategrey") +
	scale_fill_manual(values=c("black", "royalblue")) + 
	labs (title = "Burs", x = "Microbiota", y = "Burs/Adh") +
	geom_jitter(col="grey", alpha = 0.75) +
	theme_bw() + 
  theme(legend.position="none")
ting

pdf(file="DM32_AD.pdf", h=2, w=2)
print(ting)
dev.off()


wilcoxtest <- wilcox.test(Expr~cond, data=dd)
wilcoxtest

t.test(Expr~cond, data=dd)
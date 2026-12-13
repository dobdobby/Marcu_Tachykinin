getwd()
setwd("~/Dobslab Dropbox/MarcuDiana/DM34")
read.csv("TK.csv")->Dianadata

library(ggplot2)

p1 <- ggplot(Dianadata, aes(x=Microbes, y=Quantity_Mean_Normalized, fill= Microbes))
p2 <- p1 + geom_violin() +
	geom_point(colour="grey", alpha=0.5) +
	scale_fill_manual(values=c("black","dodgerblue")) +
	theme_bw() + 
	theme(legend.position="none") +
	ylab("Expression (quant. mean)") +
	xlab("Microbiota")


pdf(file="DM34_AD.pdf", h=2, w=2)
print(p2)
dev.off()

boxplot = ggplot(Dianadata,aes(x=Microbes,y=Quantity_Mean_Normalized, fill=Microbes)) +
  geom_boxplot(size = 0.5, outlier.size = 0, alpha = 0.5, width=0.6) +
  scale_fill_manual(values=c("red","blue")) + ylim(0.0, 0.5) +
 labs (title = "Tk gut expression", x = "Microbial condition", y = "Relative  expression") +
  my_theme 


#### check normality

with(Dianadata, shapiro.test(Quantity_Mean_Normalized[Microbes == "AX"]))# p = 0.98
with(Dianadata, shapiro.test(Quantity_Mean_Normalized[Microbes == "CV"])) # p = 0.049 ?

#### check variance
res.ftest <- var.test(Quantity_Mean_Normalized ~ Microbes, data = Dianadata) #p= 0.025 
res.ftest

###variances not equal - use Welch t-test

res<-t.test (Quantity_Mean_Normalized ~ Microbes, data = Dianadata) #p=0.05
res

###can also use wilcoxon - comparing the means
res <- wilcox.test(Quantity_Mean_Normalized ~ Microbes, data = Dianadata,
                   exact = FALSE) #p=0.03
res

png("~/Dobslab Dropbox/MarcuDiana/DM34/TK_ge_conf.png", height = 700, width = 700) 
print(boxplot)
dev.off()
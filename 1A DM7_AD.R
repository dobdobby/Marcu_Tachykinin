setwd("~/Dobslab Dropbox/MarcuDiana/DM7")
library(ggplot2)

read.csv("cell_countlog.csv")->CellCount
class(CellCount)
str(CellCount)
head(CellCount)
names(CellCount)
boxplot(CellCount$Conventional)
data(CellCount)
summary(CellCount)
plot(CellCount$Conventional)
ggplot(CellCount, aes(x = Conventional, y = Axenic))

	#return to original scale
CellCount$count <- 10 ^ CellCount$log10
mns <- aggregate(count ~ Condition, CellCount, mean)
mns[1,2] / mns[2,2]
mns[2,2] / mns[1,2]

help("boxplot")
boxplot(CellCount, main = "Prospero-positive cell number")
boxplot(log (CellCount +1), ylab = "Log Cell Count", main = "Voila-Gal4 positive cell number", cex.names = 1.0)

cell_count <- ggplot(CellCount, aes(x=Condition,y=log10, fill= Condition)) +
	geom_violin(size = 0.5, outlier.size = 0, alpha = 1, col="slategrey") +
	scale_fill_manual(values=c("black", "royalblue")) + 
	labs (title = "EEs/gut", x = "Microbiota", y = "N. cells (log10)") +
	geom_jitter(col="grey", alpha = 0.75) +
	theme_bw() + 
  theme(legend.position="none")
cell_count

pdf(file="DM7_AD.pdf", h=2, w=2)
print(cell_count)
dev.off()

conventional <- subset (CellCount, CellCount $ Condition == "Conventional") $ count
axenic <- subset (CellCount, CellCount $ Condition == "Axenic") $ count
t.test (log (conventional +1), log (axenic +1))
wilcox.test(conventional, axenic)


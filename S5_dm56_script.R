setwd("~/Dobslab Dropbox/MarcuDiana/DM56")
read.csv("DaGS_TkRNAi_CFU.csv")->Dianadata

boxplot = ggplot(Dianadata,aes(x=Genotype,y=log(CFU_fly+1), ymax =(3.5), fill=Genotype)) +
  geom_boxplot(size = 0.5, outlier.size = 0, alpha = 0.5) + 
  scale_fill_manual(values=c("Steelblue1","Steelblue4","Red", "Red4")) +
  labs (title = "DaGS>Uas-Tk-RNAi", x = "Condition", y = "Log CFUs/fly") +
  geom_jitter(size=2, width=0.25,show.legend=F) +
  my_theme

m1 <- aov(log(CFU_fly+1) ~ Genotype, Dianadata)
Anova(m1)
TukeyHSD((m1))
mypairs <- pairs(emmeans(m1, ~ Genotype))

write.table(mypairs, file="dm56.csv", sep=",", row.names=F, quote=F)

plot(m1)

d1 <- subset(Dianadata, rownames(Dianadata)!="23")

png("~/Dobslab Dropbox/MarcuDiana/DM56/cfu.png", height = 600, width = 700) 
print(boxplot)
dev.off()
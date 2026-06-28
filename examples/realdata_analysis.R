library(plsRcox)
library(SNFtool)
library(MASS)
library("Matrix")
library("parallel")
library(svd)
library(survival)
library(Rcpp)
library(stats)
library(pdist)
library(plyr)
library(dplyr)
library(kableExtra)
library(foreach)
library(iterators)
library(doParallel)
library(pheatmap)
library(ggplot2)
library(survminer)
library(ACAT)
require(survRM2)
library(h2o) 
library(clusterSim)
library(fpc)
library(tidyverse)
library(FactoMineR)
library(factoextra)
library(cluster)

setwd("./plsdrClust")

load("./data/methy.Rdata")
load("./data/miRNA.Rdata")
load("./data/mRNA.Rdata")
load("./data/survdat.Rdata")

source("./R/survClust_basedPLS.R")


SXmRNA=standardNormalization(mRNA)
SXmiRNA=standardNormalization(miRNA)
SXmethy=standardNormalization(methy)
survdat_sim=survdat

set.seed(1)
rnames = paste0("S",1:285)

combineDist=survClust::combineDist
x = NULL
x[[1]] =SXmRNA
x[[2]] =SXmiRNA
x[[3]] =SXmethy
rownames(x[[1]]) =  rnames
rownames(x[[2]]) =  rnames
rownames(x[[3]]) =  rnames
tt1_begain<-Sys.time()

cvrounds<-function(x,survdat,kk){
  this.fold=5
  fit<-list()
  for (i in 1:50){
    fit[[i]] = cv.survclust(x, survdat,kk,this.fold)
  }
  print(paste0("finished ", this.fold, " rounds for k= ", kk))
  return(fit)
}
ptm <- proc.time()
cv.fit1<-foreach(kk=2:6) %dopar% cvrounds(x,survdat_sim,kk)
sim.stats = getstats(cv.fit1,kk=5, cvr=50)
plotstats(sim.stats, labels=2:6, col="indianred2", cex.axis=1.5, cex.lab=1.5)

dd1 = getDist(x,survdat_sim)
cv.labels1 = consensus.summary(5,dd1, cv.fit1, survdat_sim, bty="l",plot.km=T)

surv_plsdrClust=cbind(survdat,cv.labels1)
surv_plsdrClust_fit<-survfit(Surv(survdat[,1],as.numeric(survdat[,2]))~surv_plsdrClust$cv.labels1,data=surv_plsdrClust)

windowsFonts(myFont = windowsFont("Times New Roman")) ##字体
tiff(filename = "plsdrClust.tiff",res = 300,width = 5,height = 3,units = 'in',compression = c("lzw"))
ggsurvplot(surv_plsdrClust_fit,
           ggtheme=theme(axis.ticks.length=unit(-0.1, "cm"),
                         axis.text.x = element_text(margin=unit(c(0.1,0.1,0.1,0.1), "cm")), 
                         axis.text.y = element_text(margin=unit(c(0.1,0.1,0.1,0.1), "cm")),
                         plot.background = element_rect(fill = "white"),  # 设置背景为白色
                         panel.background = element_rect(fill = "white"), # 设置面板背景为白色
                         axis.line = element_line(color = "black"),       # 设置坐标轴线颜色
                         axis.text = element_text(color = "black"),       # 设置坐标轴标签颜色
                         axis.title = element_text(color = "black")),
           legend.title = "", # 设置图例标题
           legend.labs = c("Cluster1", "Cluster2",'Cluster3','Cluster4','Cluster5'),
           xlab='Survival Time(months)',
           #font.legend = c(6),
           font.x = c(10, "black"),
           font.y = c(10, "black"),
           fontsize=6,risk.table =F,
           font.tickslab =c(10, "black"),size=0.4,
           font.legend=c(6, "black"),  # 图例字体
           palette= c( "#FA9F42","#F3533A","#8AD879","#A7226F","#5ACFC9"),
           data = survdat)
dev.off()




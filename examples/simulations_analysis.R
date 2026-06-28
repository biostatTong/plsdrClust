args <- commandArgs(TRUE)
gg <- as.integer(args[1])
t1<-Sys.time()


library(plsRcox)
library(SNFtool)
library(MASS)
library(Matrix)
library(parallel)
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


setwd("./plsdrClust")

source("./R/survClust_basedPLS.R")

#################generate simulations data
n=200
p=2000
ns=50 # numbers for each subtype
C=4
info_num=50#信号比
value_var1=4
value_var2=4
value_var3=4
truelabel=c(rep(1,ns),rep(2,ns),rep(3,ns),rep(4,ns))

K = 20;		# number of neighbors, usually (10~30)
alpha = 0.5; # hyperparameter, usually (0.3~0.8)
T= 20;

###############################################
#     generate the mRNA data                 #              
###############################################

X_mRNA=matrix(0,n,p)
X_mRNA[1:50,1:info_num]=1
X_mRNA[151:200,1:info_num]=3
X_mRNA=X_mRNA+mvrnorm(n,mu=rep(0,p),Sigma =diag(value_var1,nrow=p,ncol=p))

X_miRNA=matrix(0,n,p)
X_miRNA[51:100,1:info_num]=2
X_miRNA[151:200,1:info_num]=3
X_miRNA=X_miRNA+mvrnorm(n,mu=rep(0,p),Sigma =diag(value_var2,nrow=p,ncol=p))

X_methy=matrix(0,n,p)
X_methy[1:100,1:info_num]=2
X_methy[101:150,1:info_num]=1
X_methy[151:200,1:info_num]=3
X_methy=X_methy+mvrnorm(n,mu=rep(0,p),Sigma =diag(value_var3,nrow=p,ncol=p))

#####################################################
#
# step 2: standard the data                         #  
#                                           
#####################################################

SXmRNA=standardNormalization(X_mRNA)
SXmiRNA=standardNormalization(X_miRNA)
SXmethy=standardNormalization(X_methy)

rnames = paste0("S",1:n)
names(truelabel) = rnames

##Next we simulate a survival dataset with overall survival as the end
#point with 4 groups with median survival time as 2yrs, 3yrs,4yrs and
#5yrs respectively.s event, c time

l1 = log(2)/5
l2 = log(2)/4
l3 = log(2)/3
l4 = log(2)/2

s1<-rexp(ns,rate=l1)
c1<-runif(ns,0,10)
s2<-rexp(ns,rate=l2)
c2<-runif(ns,0,10)
s3<-rexp(ns,rate=l3)
c3<-runif(ns,0,10)
s4<-rexp(ns,rate=l4)
c4<-runif(ns,0,10)

t1 = pmin(s1,c1)
t2 = pmin(s2,c2)
t3 = pmin(s3,c3)
t4 = pmin(s4,c4)

#survial status and time 
event = c((t1==s1),(t2==s2),(t3==s3),(t4==s4))
time = c(t1,t2,t3,t4)
survdat_sim = cbind(time, event)
rownames(survdat_sim) = rnames
survdat_sim_turelable=as.data.frame(cbind(survdat_sim,truelabel))

combineDist=survClust::combineDist
tt1_begain<-Sys.time()

x = NULL
x[[1]] =SXmRNA
x[[2]] =SXmiRNA
x[[3]] =SXmethy
rownames(x[[1]]) =  rnames
rownames(x[[2]]) =  rnames
rownames(x[[3]]) =  rnames
cvrounds<-function(x,survdat,kk){
  this.fold=5
  fit<-list()
  for (i in 1:10){
    fit[[i]] = cv.survclust(x, survdat,kk,this.fold)
  }
  print(paste0("finished ", this.fold, " rounds for k= ", kk))
  return(fit)
}

cv.fit1<-foreach(kk=3:5) %dopar% cvrounds(x,survdat_sim,kk)
dd1 = getDist(x,survdat_sim)
cv.labels1 = consensus.summary(4,dd1, cv.fit1, survdat_sim, bty="l",plot.km=FALSE)

tt1_end<-Sys.time()
time_count1=tt1_end-tt1_begain
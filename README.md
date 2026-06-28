# plsdrClust

![overview](./Figure1.jpg)
===========================================================================
## 1 Overview
Most existing multi-omics integrative subtyping methods are based primarily on unsupervised clustering of molecular profiles and do not explicitly incorporate patient survival information, which may hinder the identification of clinically relevant and prognostically distinct subtypes. Here, we propose plsdrClust, a scalable and outcome-guided multi-omics integration framework for clinically relevant cancer subtyping.

plsdrClust introduces a survival outcome-guided latent space projection strategy that preserves latent feature consistency between training and testing sets during cross-validated clustering, enabling scalable and accurate identification for clinically relevant cancer subtyping. By combining the strengths of outcome-guided dimension reduction, survival-weighted distance modeling, and cross-validated subtype assignment, plsdrClust offers a unified framework for linking molecular heterogeneity to clinical prognosis. An overview of the plsdrClust method is shown in Figure 1. Specifically, plsdrClust performs subtyping through a five-stage process: (1) Survival-guided representation learning. For each omics dataset, PLSDR is applied to the training samples to extract low-dimensional latent components that maximize covariance with survival outcomes; (2) Construction of survival-weighted distance matrices. Inter-sample distance matrices are computed from the learned latent components. These distances are weighted based on the statistical significance of coefficients derived from a Cox proportional hazards model with multiple latent components as predictors fitted on the training data; (3) Cross-omics distance integration. The survival-weighted distance matrices across omics layers are integrated into a unified distance structure to comprehensively capture molecular heterogeneity under outcome guidance; (4) Subtype discovery. k-means clustering is performed on the integrated distance structure of the training samples to identify molecular subtypes; (5) Cross-validation. plsdrClust incorporates survival outcome information for patients clustering. K-fold cross-validation is employed to reduce overfitting and improve model generalizability. To improve model robustness, we aggregate results across multiple rounds of cross-validation.

The plsdrClust package provides a scalable and outcome-guided framework that facilitates the analysis of large-scale multi-omics datasets and has the potential to advance precision oncology and improve patient stratification.

## 2 Installation
Prior to running, please first install the following required R packages
```r
install.packages("plsRcox")
install.packages('survClust')
```

## 3 DEBUG
Please feel free to contact us if you have problems running our tool at wangtong3@sxmu.edu.cn.
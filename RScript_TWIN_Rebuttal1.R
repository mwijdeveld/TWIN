rm(list=ls())

##### Load needed packages #####
library("reticulate")
library("phyloseq")
library('igraph')
library("ggplot2")
library("vegan")
library("xlsx")
library("ape")
library("dplyr")
library("data.table")
library("readxl")
library("ggthemes")
library("rio")
library("ggpubr")
library("ggsci")
library("foreign")
library("devtools")
library("tidyr")
library("rlang")
library("digest")
library("DescTools")
library("splines")
library("tidyverse")
library("nlme")
library("splines")
library("grid")
library("tableone")
library("Hmisc")
library("xgboost")
library("abjutils")
library("corrplot")
library("survey")
library("scales")
library("plyr")
library("reshape2")
library("png")
library("grid")
library("gridExtra")
library("bit64")
library("RColorBrewer")
library("gplots")
library("readxl")
library("ppcor")

##### Set correct working directory #####
getwd()
roipath <- ("L:/basic/divi/Projects/apraise/Other_Projects/Twin/Studie1/")
setwd(roipath)

##### Import dataset #####
ROI <- rio :: import("Twin_sample_ROI.xlsx")
ASV <- rio :: import("OTU_Twin_model.xlsx")
data <- rio :: import("Combined_Dataset.xlsx")
Dif <- rio :: import("Difference_analysis.xlsx")

ROI$Group[ROI$Group==0] <- 'Lean Twin'
ROI$Group[ROI$Group==1] <- 'Heavy Twin'
ROI$Twinpair <- as.character(ROI$Twinpair)
comps <- list(c('Lean Twin', 'Heavy Twin'))

##### Alleen runnen als je specifiek twin pair wil verwijderen (e.g. 14 ivm klein BMI verschil) #####
data <- data %>% filter(!Twinpair %in% '16')
Dif <- Dif %>% filter(!Twinpair %in% '16')

##### Zet thema voor figuren #####
theme_Publication <- function(base_size=12, base_family="sans") {
  (theme_foundation(base_size=base_size, base_family=base_family)
   + theme(plot.title = element_text(face = "bold",
                                     size = rel(1.0), hjust = 0.5),
           #family = 'Helvetica'
           text = element_text(),
           panel.background = element_rect(colour = NA),
           plot.background = element_rect(colour = NA),
           panel.border = element_rect(colour = NA),
           axis.title = element_text(face = "bold",size = rel(0.8)),
           #axis.title.y = element_text(angle=90,vjust =2), # TURN back on als je y label wil
           #axis.title.x = element_text(vjust = -0.2), # TURN back on als je x label wil
           axis.text = element_text(), 
           axis.line = element_line(colour="black"),
           axis.ticks.x = element_line(),
           axis.ticks.y = element_blank(),
           panel.grid.major = element_line(colour="#f0f0f0"),
           panel.grid.minor = element_blank(),
           legend.key = element_rect(colour = NA), # TURN BACK ON als je legend wil
           legend.position = "none", # verander in "right" als je legend wil
           # legend.direction = "horizontal",
           legend.key.size= unit(0.2, "cm"), # TURN BACK ON als je legend wil
           legend.spacing  = unit(0, "cm"), # TURN BACK ON als je legend wil
           # legend.title = element_text(face="italic"),
           plot.margin=unit(c(5,5,5,5),"mm"),
           strip.background=element_rect(colour="#f0f0f0",fill="#f0f0f0"),
           strip.text = element_text(face="bold"),
           plot.caption = element_text(face = "italic", size=rel(0.6))
   ))
}

##### Pooled analysis #####
# Select relevant columns dataset pooled analysis
bil_use <- data[,c("HCvsLC_bil_amygdala", 
                   "HCvsLC_bil_caudate", 
                   "HCvsLC_bil_insula", 
                   "HCvsLC_bil_putamen", 
                   "HCvsNF_bil_amygdala", 
                   "HCvsNF_bil_caudate", 
                   "HCvsNF_bil_insula", 
                   "HCvsNF_bil_putamen")]

ASVs_use <- data[,c("Otu00204", 
                    "Otu00564", 
                    "Otu00323", 
                    "Otu00076", 
                    "Otu00173", 
                    "Otu00172", 
                    "Otu00135", 
                    "Otu00136", 
                    "Otu00260", 
                    "Otu00207", 
                    "Otu00269", 
                    "Otu00596", 
                    "Otu00095", 
                    "Otu00007")]

# Perform paired t-test
t.test(
  data_wide$Group_0,
  data_wide$Group_1,
  paired = TRUE
)

##### Alleen runnen als je selectief wil analyseren #####

##### Remove outliers fMRI data
# 2.5 SD approach for outlier removal #
for(i in 1:8){
  positie <- bil_use[, i]
  outlier.LThr.STR <- mean(positie, na.rm=TRUE) - 2.5*sd(positie, na.rm=TRUE) # lower threshold
  outlier.UThr.STR <- mean(positie, na.rm=TRUE) + 2.5*sd(positie, na.rm=TRUE) # upper threshold
  
  STR_removed <- sum(positie>outlier.UThr.STR, na.rm=TRUE) + sum(positie<outlier.LThr.STR, na.rm=TRUE)
  bil_use[i][bil_use[i]>outlier.UThr.STR] <- NA
  bil_use[i][bil_use[i]<outlier.LThr.STR] <- NA
}

# IQR approach for outlier removal #
df_clean <- bil_use

for (col in names(df_clean)) {
  
  Q1 <- quantile(df_clean[[col]], 0.25, na.rm = TRUE)
  Q3 <- quantile(df_clean[[col]], 0.75, na.rm = TRUE)
  IQR_value <- IQR(df_clean[[col]], na.rm = TRUE)
  
  lower_bound <- Q1 - 1.5 * IQR_value
  upper_bound <- Q3 + 1.5 * IQR_value
  
  # Replace outliers with NA
  df_clean[[col]][
    df_clean[[col]] < lower_bound |
      df_clean[[col]] > upper_bound
  ] <- NA
}

bil_use <- df_clean
colSums(is.na(bil_use))

##### Remove outliers microbiota data
for(i in 1:14){
  positie <- ASVs_use[, i]
  outlier.LThr.STR <- mean(positie, na.rm=TRUE) - 3*sd(positie, na.rm=TRUE) # lower threshold
  outlier.UThr.STR <- mean(positie, na.rm=TRUE) + 3*sd(positie, na.rm=TRUE) # upper threshold
  
  STR_removed <- sum(positie>outlier.UThr.STR, na.rm=TRUE) + sum(positie<outlier.LThr.STR, na.rm=TRUE)
  ASVs_use[i][ASVs_use[i]>outlier.UThr.STR] <- NA
  ASVs_use[i][ASVs_use[i]<outlier.LThr.STR] <- NA
}

colSums(is.na(ASVs_use))

##### Create matrices for corplots #####
# In the case of entire dataset (no difference), no transposing needed
# Create corplots, first for entire dataset #
# Create correlation matrix
dat.cor <- cor(bil_use, ASVs_use, use = "complete.obs", method = "spearman")
# Export matrix to excel file
# write.xlsx(dat.cor, 'cor_matrix.xlsx')

# Create the p-value matrix
p.cor.full <- rcorr(as.matrix(cbind(bil_use, ASVs_use)), type = "spearman")$P

p.cor <- p.cor.full[
  colnames(bil_use),
  colnames(ASVs_use)
]

# Export matrix to excel file
# write.xlsx(p.cor, 'p_matrix.xlsx')

# Check for equal dimensions between matrices: this is the case
dim(dat.cor)
dim(p.cor)

##### Figure 2 #####
# Create plot from correlation matrix including p-values with final two axis text from cols red
# Directly saving them into jpeg, png and pdf file respectively
jpeg("Figure2_rebuttal1.jpeg",
     width = 3000,
     height = 2000,
     res = 300)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
#    if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
      text(j, nrow - i + 1,
           labels = sprintf("%.2f", p.cor[i, j]),
           cex = 1.0,
           col = "black")
    }
  }
#}

dev.off()

jpeg("Figure2_rebuttal1_sigonly.jpeg",
     width = 3000,
     height = 2000,
     res = 300)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
        if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", p.cor[i, j]),
         cex = 1.0,
         col = "black")
  }
}
}

dev.off()

png("Figure2_rebuttal1.png",
    width = 3000,
    height = 2000,
    res = 300)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
#        if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", p.cor[i, j]),
         cex = 1.0,
         col = "black")
  }
}
#}

dev.off()

png("Figure2_rebuttal1_sigonly.png",
    width = 3000,
    height = 2000,
    res = 300)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
            if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", p.cor[i, j]),
         cex = 1.0,
         col = "black")
  }
}
}

dev.off()

cairo_pdf("Figure2_rebuttal1.pdf",
    width = 12,
    height = 8)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
#            if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", p.cor[i, j]),
         cex = 1.0,
         col = "black")
  }
}
#}

dev.off()

cairo_pdf("Figure2_rebuttal1_sigonly.pdf",
          width = 12,
          height = 8)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
                if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", p.cor[i, j]),
         cex = 1.0,
         col = "black")
  }
}
}

dev.off()

##### Alleen runnen als je pooled analyses wil corrigeren voor twinpair nummer #####
# Select relevant columns dataset pooled analysis
bil_use <- data[,c("HCvsLC_bil_amygdala", 
                   "HCvsLC_bil_caudate", 
                   "HCvsLC_bil_insula", 
                   "HCvsLC_bil_putamen", 
                   "HCvsNF_bil_amygdala", 
                   "HCvsNF_bil_caudate", 
                   "HCvsNF_bil_insula", 
                   "HCvsNF_bil_putamen",
                   "Twinpair")]

ASVs_use <- data[,c("Otu00204", 
                    "Otu00564", 
                    "Otu00323", 
                    "Otu00076", 
                    "Otu00173", 
                    "Otu00172", 
                    "Otu00135", 
                    "Otu00136", 
                    "Otu00260", 
                    "Otu00207", 
                    "Otu00269", 
                    "Otu00596", 
                    "Otu00095", 
                    "Otu00007",
                    "Twinpair")]

# Create corrected correlation matrix
bil_use$Twinpair <- as.factor(bil_use$Twinpair)
ASVs_use$Twinpair <- as.factor(ASVs_use$Twinpair)

Twinpair_dummy <- model.matrix(~ Twinpair, data = bil_use)[, -1, drop = FALSE]

bil_data <- bil_use[, -ncol(bil_use), drop = FALSE]
ASVs_data <- ASVs_use[, -ncol(ASVs_use), drop = FALSE]

dat.cor <- matrix(
  NA,
  nrow = ncol(bil_data),
  ncol = ncol(ASVs_data),
  dimnames = list(colnames(bil_data), colnames(ASVs_data))
)

dat.p <- dat.cor

for (i in seq_len(ncol(bil_data))) {
  for (j in seq_len(ncol(ASVs_data))) {
    
    temp <- data.frame(
      x = bil_data[[i]],
      y = ASVs_data[[j]],
      Twinpair_dummy
    )
    
    temp <- na.omit(temp)
    
    if (nrow(temp) > ncol(Twinpair_dummy) + 2 &&
        length(unique(temp$x)) > 1 &&
        length(unique(temp$y)) > 1) {
      
      result <- pcor.test(
        temp$x,
        temp$y,
        temp[, -(1:2), drop = FALSE],
        method = "spearman"
      )
      
      dat.cor[i, j] <- result$estimate
      dat.p[i, j] <- result$p.value
    }
  }
}

# Create corrected figure 1
jpeg("Figure2_rebuttal1.jpeg",
     width = 3000,
     height = 2000,
     res = 300)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

# Create corrected jpeg Figure 2
for (i in 1:nrow) {
  for (j in 1:ncol) {
#        if (!is.na(dat.p[i, j]) && dat.p[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", dat.p[i, j]),
         cex = 1.0,
         col = "black")
  }
}
#}

dev.off()

png("Figure2_rebuttal1.png",
    width = 3000,
    height = 2000,
    res = 300)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
#            if (!is.na(dat.p[i, j]) && dat.p[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", dat.p[i, j]),
         cex = 1.0,
         col = "black")
  }
}
#}

dev.off()

cairo_pdf("Figure2_rebuttal1.pdf",
          width = 12,
          height = 8)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
#                if (!is.na(dat.p[i, j]) && dat.p[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", dat.p[i, j]),
         cex = 1.0,
         col = "black")
  }
}
#}

dev.off()



##### Dif analysis #####
# Select relevant columns dataset dif analysis
Dif <- Dif[,]

bil_dif <- Dif[,c("HCvsLC_amygdala", 
                   "HCvsLC_caudate", 
                   "HCvsLC_insula", 
                   "HCvsLC_putamen", 
                   "HCvsNF_amygdala", 
                   "HCvsNF_caudate", 
                   "HCvsNF_insula", 
                   "HCvsNF_putamen")]

ASVs_dif <- Dif[,c("Otu00204", 
                    "Otu00564", 
                    "Otu00323", 
                    "Otu00076", 
                    "Otu00173", 
                    "Otu00172", 
                    "Otu00135", 
                    "Otu00136", 
                    "Otu00260", 
                    "Otu00207", 
                    "Otu00269", 
                    "Otu00596", 
                    "Otu00095", 
                    "Otu00007")]

##### Alleen runnen als je diff data selectief wil analyseren #####
##### Remove outliers fMRI difference data
# 2.5 SD approach for outlier removal #
for(i in 1:8){
  positie <- bil_dif[, i]
  outlier.LThr.STR <- mean(positie, na.rm=TRUE) - 2.5*sd(positie, na.rm=TRUE) # lower threshold
  outlier.UThr.STR <- mean(positie, na.rm=TRUE) + 2.5*sd(positie, na.rm=TRUE) # upper threshold
  
  STR_removed <- sum(positie>outlier.UThr.STR, na.rm=TRUE) + sum(positie<outlier.LThr.STR, na.rm=TRUE)
  bil_dif[i][bil_dif[i]>outlier.UThr.STR] <- NA
  bil_dif[i][bil_dif[i]<outlier.LThr.STR] <- NA
}

colSums(is.na(bil_dif))

# IQR approach for outlier removal #
df_clean <- bil_dif

for (col in names(df_clean)) {
  
  Q1 <- quantile(df_clean[[col]], 0.25, na.rm = TRUE)
  Q3 <- quantile(df_clean[[col]], 0.75, na.rm = TRUE)
  IQR_value <- IQR(df_clean[[col]], na.rm = TRUE)
  
  lower_bound <- Q1 - 1.5 * IQR_value
  upper_bound <- Q3 + 1.5 * IQR_value
  
  # Replace outliers with NA
  df_clean[[col]][
    df_clean[[col]] < lower_bound |
      df_clean[[col]] > upper_bound
  ] <- NA
}

bil_dif <- df_clean
colSums(is.na(bil_dif))

##### Remove outliers microbiota difference data
# 2.5 SD approach for outlier removal #
for(i in 1:14){
  positie <- ASVs_dif[, i]
  outlier.LThr.STR <- mean(positie, na.rm=TRUE) - 3*sd(positie, na.rm=TRUE) # lower threshold
  outlier.UThr.STR <- mean(positie, na.rm=TRUE) + 3*sd(positie, na.rm=TRUE) # upper threshold
  
  STR_removed <- sum(positie>outlier.UThr.STR, na.rm=TRUE) + sum(positie<outlier.LThr.STR, na.rm=TRUE)
  ASVs_dif[i][ASVs_dif[i]>outlier.UThr.STR] <- NA
  ASVs_dif[i][ASVs_dif[i]<outlier.LThr.STR] <- NA
}

colSums(is.na(ASVs_dif))

##### Do not remove outliers covariates difference data 


##### Create correlation matrices for correlation plot #####
dat.cor <- cor(bil_dif, ASVs_dif, use = "complete.obs", method = "spearman")

dim(bil_dif)
dim(ASVs_dif)

p.cor.full <- rcorr(as.matrix(cbind(bil_dif, ASVs_dif)), type = "spearman")$P

p.cor <- p.cor.full[
  colnames(bil_dif),
  colnames(ASVs_dif)
]

#Check for equal dimensions between matrices: this is the case
dim(dat.cor)
dim(p.cor)

##### Figure 3 #####
# Create plot from correlation matrix including p-values with final two axis text from cols red
# Directly saving them into jpeg, png and pdf file respectively
jpeg("Figure3_rebuttal1.jpeg",
     width = 3000,
     height = 2000,
     res = 300)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
#        if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", p.cor[i, j]),
         cex = 1.0,
         col = "black")
  }
}
#}

dev.off()

jpeg("Figure3_rebuttal1_sigonly.jpeg",
     width = 3000,
     height = 2000,
     res = 300)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
            if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", p.cor[i, j]),
         cex = 1.0,
         col = "black")
  }
}
}

dev.off()

png("Figure3_rebuttal1.png",
    width = 3000,
    height = 2000,
    res = 300)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
#            if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", p.cor[i, j]),
         cex = 1.0,
         col = "black")
  }
}
#}

dev.off()

png("Figure3_rebuttal1_sigonly.png",
    width = 3000,
    height = 2000,
    res = 300)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
                if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", p.cor[i, j]),
         cex = 1.0,
         col = "black")
  }
}
}

dev.off()

cairo_pdf("Figure3_rebuttal1.pdf",
          width = 12,
          height = 8)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
#            if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", p.cor[i, j]),
         cex = 1.0,
         col = "black")
  }
}
#}

dev.off()

cairo_pdf("Figure3_rebuttal1_sigonly.pdf",
          width = 12,
          height = 8)

corrplot(as.matrix(dat.cor),
         method = "circle",
         tl.col = c(rep("black", ncol(dat.cor) - 2),
                    "red", "red"),
         tl.cex = 1.5,
         tl.offset = 0.3,
         addrect = 1)

nrow <- nrow(dat.cor)
ncol <- ncol(dat.cor)

for (i in 1:nrow) {
  for (j in 1:ncol) {
                if (!is.na(p.cor[i, j]) && p.cor[i, j] < 0.05) {
    text(j, nrow - i + 1,
         labels = sprintf("%.2f", p.cor[i, j]),
         cex = 1.0,
         col = "black")
  }
}
}

dev.off()

##### Figure 4 crude models #####
##### Plots significant z-score vs OTU abundance correlations for main article #####
##### A. 
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Otu00095, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl1 <- ggplot(Dif, aes(x = Otu00095, y = HCvsLC_amygdala)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "red", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00095 abundance",
    y = "Dif. HCvsLC amygdala z-score"
  )
pl1

getwd()
ggsave(pl1, filename = 'Figure4_A.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl1, filename = 'Figure4_A.png', width = 7, height = 5, device = 'png')
ggsave(pl1, filename = 'Figure4_A.jpg', width = 7, height = 5, device = 'jpeg')

#summary(LM)
#confint(LM, level = 0.95)

##### B. 
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Otu00172, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl2 <- ggplot(Dif, aes(x = Otu00172, y = HCvsLC_amygdala)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "blue", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.8, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00172 abundance",
    y = "Dif. HCvsLC amygdala z-score"
  )
pl2

getwd()
ggsave(pl2, filename = 'Figure4_B.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl2, filename = 'Figure4_B.png', width = 7, height = 5, device = 'png')
ggsave(pl2, filename = 'Figure4_B.jpg', width = 7, height = 5, device = 'jpeg')

#summary(LM)
#confint(LM, level = 0.95)

##### C. 
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Otu00136, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl3 <- ggplot(Dif, aes(x = Otu00136, y = HCvsLC_amygdala)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "blue", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.1, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00136 abundance",
    y = "Dif. HCvsLC amygdala z-score"
  )
pl3

getwd()
ggsave(pl3, filename = 'Figure4_C.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl3, filename = 'Figure4_C.png', width = 7, height = 5, device = 'png')
ggsave(pl3, filename = 'Figure4_C.jpg', width = 7, height = 5, device = 'jpeg')

#summary(LM)
#confint(LM, level = 0.95)

##### Combine 3 plots into Figure 4 #####
plots <- ggarrange(pl1, pl2, pl3,
                   labels = c("A", "B", "C"),
                   ncol = 2, nrow = 2)
plots

plots <- annotate_figure(plots, top = text_grob("Correlations between OTU abundance differences and central amygdala response",
                                                 color = "black", face = "bold", size = 22))

ggsave(plots, filename = 'Figure4_crude.pdf', width = 14, height = 12, device = 'pdf')
ggsave(plots, filename = 'Figure4_crude.png', width = 14, height = 12, device = 'png')
ggsave(plots, filename = 'Figure4_crude.jpg', width = 14, height = 12, device = 'jpeg')

##### Figure 4 corrected models #####
##### Plots significant z-score vs OTU abundance correlations for main article #####
##### A. 
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Otu00095 + BMI_diff + BMI_lean, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl1 <- ggplot(Dif, aes(x = Otu00095, y = HCvsLC_amygdala)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "red", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00095 abundance",
    y = "Dif. HCvsLC amygdala z-score"
  )
pl1

getwd()
ggsave(pl1, filename = 'Figure4_A_corrected.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl1, filename = 'Figure4_A_corrected.png', width = 7, height = 5, device = 'png')
ggsave(pl1, filename = 'Figure4_A_corrected.jpg', width = 7, height = 5, device = 'jpeg')

##### B. 
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Otu00172 + BMI_diff + BMI_lean, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl2 <- ggplot(Dif, aes(x = Otu00172, y = HCvsLC_amygdala)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "blue", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.5, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00172 abundance",
    y = "Dif. HCvsLC amygdala z-score"
  )
pl2

getwd()
ggsave(pl2, filename = 'Figure4_B_corrected.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl2, filename = 'Figure4_B_corrected.png', width = 7, height = 5, device = 'png')
ggsave(pl2, filename = 'Figure4_B_corrected.jpg', width = 7, height = 5, device = 'jpeg')

##### C. 
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Otu00136 + BMI_diff + BMI_lean, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl3 <- ggplot(Dif, aes(x = Otu00136, y = HCvsLC_amygdala)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "blue", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.1, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00136 abundance",
    y = "Dif. HCvsLC amygdala z-score"
  )
pl3

getwd()
ggsave(pl3, filename = 'Figure4_C_corrected.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl3, filename = 'Figure4_C_corrected.png', width = 7, height = 5, device = 'png')
ggsave(pl3, filename = 'Figure4_C_corrected.jpg', width = 7, height = 5, device = 'jpeg')

##### Combine 3 plots into corrected Figure 4 #####
plots <- ggarrange(pl1, pl2, pl3,
                   labels = c("A", "B", "C"),
                   ncol = 2, nrow = 2)
plots

plots <- annotate_figure(plots, top = text_grob("Corrected correlation models between OTU abundance differences and central amygdala response",
                                                color = "black", face = "bold", size = 20))

ggsave(plots, filename = 'Figure4_corrected.pdf', width = 14, height = 12, device = 'pdf')
ggsave(plots, filename = 'Figure4_corrected.png', width = 14, height = 12, device = 'png')
ggsave(plots, filename = 'Figure4_corrected.jpg', width = 14, height = 12, device = 'jpeg')

##### Figure 4 corrected models including percentage fat and alcohol intake #####
##### Plots significant z-score vs OTU abundance correlations for main article #####
##### A. 
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Otu00095 + BMI_diff + BMI_lean + Fat_intake_perc + Alcohol_intake_perc, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl1 <- ggplot(Dif, aes(x = Otu00095, y = HCvsLC_amygdala)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "red", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00095 abundance",
    y = "Dif. HCvsLC amygdala z-score"
  )
pl1

getwd()
ggsave(pl1, filename = 'Figure4_A_corrected.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl1, filename = 'Figure4_A_corrected.png', width = 7, height = 5, device = 'png')
ggsave(pl1, filename = 'Figure4_A_corrected.jpg', width = 7, height = 5, device = 'jpeg')

##### B. 
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Otu00172 + BMI_diff + BMI_lean + Fat_intake + Alcohol_intake, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl2 <- ggplot(Dif, aes(x = Otu00172, y = HCvsLC_amygdala)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "blue", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.5, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00172 abundance",
    y = "Dif. HCvsLC amygdala z-score"
  )
pl2

getwd()
ggsave(pl2, filename = 'Figure4_B_corrected.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl2, filename = 'Figure4_B_corrected.png', width = 7, height = 5, device = 'png')
ggsave(pl2, filename = 'Figure4_B_corrected.jpg', width = 7, height = 5, device = 'jpeg')

##### C. 
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Otu00136 + BMI_diff + BMI_lean + Fat_intake + Alcohol_intake, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl3 <- ggplot(Dif, aes(x = Otu00136, y = HCvsLC_amygdala)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "blue", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.1, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00136 abundance",
    y = "Dif. HCvsLC amygdala z-score"
  )
pl3

getwd()
ggsave(pl3, filename = 'Figure4_C_corrected.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl3, filename = 'Figure4_C_corrected.png', width = 7, height = 5, device = 'png')
ggsave(pl3, filename = 'Figure4_C_corrected.jpg', width = 7, height = 5, device = 'jpeg')

##### Combine 3 plots into corrected Figure 4 #####
plots <- ggarrange(pl1, pl2, pl3,
                   labels = c("A", "B", "C"),
                   ncol = 2, nrow = 2)
plots

plots <- annotate_figure(plots, top = text_grob("Corrected correlation models between OTU abundance differences and central amygdala response",
                                                color = "black", face = "bold", size = 20))

ggsave(plots, filename = 'Figure4_corrected.pdf', width = 14, height = 12, device = 'pdf')
ggsave(plots, filename = 'Figure4_corrected.png', width = 14, height = 12, device = 'png')
ggsave(plots, filename = 'Figure4_corrected.jpg', width = 14, height = 12, device = 'jpeg')


##### Supplementary Figure 1 #####
##### A.
LM <- lm(Dif$Otu00095 ~ Dif$BMI_diff, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl1 <- ggplot(Dif, aes(x = Otu00095, y = BMI_diff)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "blue", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00095 abundance",
    y = "BMI difference"
  )
pl1

getwd()
ggsave(pl1, filename = 'SupplemetaryFigure1_A.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl1, filename = 'SupplemetaryFigure1_A.png', width = 7, height = 5, device = 'png')
ggsave(pl1, filename = 'SupplemetaryFigure1_A.jpg', width = 7, height = 5, device = 'jpeg')

##### B.
LM <- lm(Dif$Otu00136 ~ Dif$BMI_diff, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl2 <- ggplot(Dif, aes(x = Otu00136, y = BMI_diff)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "red", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00136 abundance",
    y = "BMI difference"
  )
pl2

getwd()
ggsave(pl2, filename = 'SupplemetaryFigure1_B.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl2, filename = 'SupplemetaryFigure1_B.png', width = 7, height = 5, device = 'png')
ggsave(pl2, filename = 'SupplemetaryFigure1_B.jpg', width = 7, height = 5, device = 'jpeg')

##### Combine 2 plots into Supplementary Figure 1 #####
plots <- ggarrange(pl1, pl2,
                   labels = c("A", "B"),
                   ncol = 2, nrow = 1)
plots

plots <- annotate_figure(plots, top = text_grob("Correlations between OTU abundance differences and BMI difference",
                                                color = "black", face = "bold", size = 22))

ggsave(plots, filename = 'SupplementaryFigure1.pdf', width = 12, height = 5, device = 'pdf')
ggsave(plots, filename = 'SupplementaryFigure1.png', width = 12, height = 5, device = 'png')
ggsave(plots, filename = 'SupplementaryFigure1.jpg', width = 12, height = 5, device = 'jpeg')

##### Supplementary Figure 2 #####
##### A.
LM <- lm(Dif$Otu00095 ~ Dif$Fat_per_diff, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl1 <- ggplot(Dif, aes(x = Otu00095, y = Fat_per_diff)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "blue", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.5, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00095 abundance",
    y = "Fat percentage difference"
  )
pl1

ggsave(pl1, filename = 'SupplemetaryFigure2_A.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl1, filename = 'SupplemetaryFigure2_A.png', width = 7, height = 5, device = 'png')
ggsave(pl1, filename = 'SupplemetaryFigure2_A.jpg', width = 7, height = 5, device = 'jpeg')

##### B.
LM <- lm(Dif$Otu00136 ~ Dif$Fat_per_diff, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl2 <- ggplot(Dif, aes(x = Otu00136, y = Fat_per_diff)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "red", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00136 abundance",
    y = "Fat percentage difference"
  )
pl2

ggsave(pl2, filename = 'SupplemetaryFigure2_B.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl2, filename = 'SupplemetaryFigure2_B.png', width = 7, height = 5, device = 'png')
ggsave(pl2, filename = 'SupplemetaryFigure2_B.jpg', width = 7, height = 5, device = 'jpeg')

##### Combine 2 plots into Supplementary Figure 2 #####
plots <- ggarrange(pl1, pl2,
                   labels = c("A", "B"),
                   ncol = 2, nrow = 1)
plots

plots <- annotate_figure(plots, top = text_grob("Correlations between OTU abundance differences and body fat percentage",
                                                color = "black", face = "bold", size = 22))

ggsave(plots, filename = 'SupplementaryFigure2.pdf', width = 12, height = 5, device = 'pdf')
ggsave(plots, filename = 'SupplementaryFigure2.png', width = 12, height = 5, device = 'png')
ggsave(plots, filename = 'SupplementaryFigure2.jpg', width = 12, height = 5, device = 'jpeg')

##### Supplementary Figure 3 #####
##### A.
LM <- lm(Dif$Otu00095 ~ Dif$WHRatio_diff, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl1 <- ggplot(Dif, aes(x = Otu00095, y = WHRatio_diff)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "blue", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.5, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00095 abundance",
    y = "Waist-hip ratio difference"
  )
pl1

ggsave(pl1, filename = 'SupplemetaryFigure3_A.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl1, filename = 'SupplemetaryFigure3_A.png', width = 7, height = 5, device = 'png')
ggsave(pl1, filename = 'SupplemetaryFigure3_A.jpg', width = 7, height = 5, device = 'jpeg')

##### B.
LM <- lm(Dif$Otu00095 ~ Dif$Waist_diff, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl2 <- ggplot(Dif, aes(x = Otu00095, y = Waist_diff)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "blue", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.5, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00095 abundance",
    y = "Waist circumference difference"
  )
pl2

ggsave(pl2, filename = 'SupplemetaryFigure3_B.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl2, filename = 'SupplemetaryFigure3_B.png', width = 7, height = 5, device = 'png')
ggsave(pl2, filename = 'SupplemetaryFigure3_B.jpg', width = 7, height = 5, device = 'jpeg')

##### C.
LM <- lm(Dif$Otu00136 ~ Dif$Waist_diff, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl3 <- ggplot(Dif, aes(x = Otu00136, y = Waist_diff)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "red", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.5, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. OTU00136 abundance",
    y = "Waist circumference difference"
  )
pl3

ggsave(pl3, filename = 'SupplemetaryFigure3_C.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl3, filename = 'SupplemetaryFigure3_C.png', width = 7, height = 5, device = 'png')
ggsave(pl3, filename = 'SupplemetaryFigure3_C.jpg', width = 7, height = 5, device = 'jpeg')

##### Combine 3 plots into Supplementary Figure 3 #####
plots <- ggarrange(pl1, pl2, pl3,
                   labels = c("A", "B", "C"),
                   ncol = 2, nrow = 2)
plots

plots <- annotate_figure(plots, top = text_grob("Correlations between OTU abundance differences and waist-hip ratio and waist circumference",
                                                color = "black", face = "bold", size = 20))

ggsave(plots, filename = 'SupplemetaryFigure3.pdf', width = 14, height = 12, device = 'pdf')
ggsave(plots, filename = 'SupplemetaryFigure3.png', width = 14, height = 12, device = 'png')
ggsave(plots, filename = 'SupplemetaryFigure3.jpg', width = 14, height = 12, device = 'jpeg')

##### Supplementary Figure 4 #####
##### A.
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$BMI_diff, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl1 <- ggplot(Dif, aes(x = HCvsLC_amygdala, y = BMI_diff)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "red", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. HC vs LC contrast - amygdala",
    y = "BMI difference"
  )
pl1

ggsave(pl1, filename = 'SupplemetaryFigure4_A.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl1, filename = 'SupplemetaryFigure4_A.png', width = 7, height = 5, device = 'png')
ggsave(pl1, filename = 'SupplemetaryFigure4_A.jpg', width = 7, height = 5, device = 'jpeg')

##### B.
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Fat_per_diff, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl2 <- ggplot(Dif, aes(x = HCvsLC_amygdala, y = Fat_per_diff)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "red", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. HC vs LC contrast - amygdala",
    y = "Body fat percentage difference"
  )
pl2

ggsave(pl2, filename = 'SupplemetaryFigure4_B.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl2, filename = 'SupplemetaryFigure4_B.png', width = 7, height = 5, device = 'png')
ggsave(pl2, filename = 'SupplemetaryFigure4_B.jpg', width = 7, height = 5, device = 'jpeg')

##### C.
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Waist_diff, data=Dif)
R2 <- summary(LM)$r.squared
p <- summary(LM)$coefficients[2, 4]

pl3 <- ggplot(Dif, aes(x = HCvsLC_amygdala, y = Waist_diff)) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = TRUE, color = "red", fill = "grey", na.rm = TRUE) +
  geom_point(size = 3, alpha = 0.7, color = "black", na.rm = TRUE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("R² = ", round(R2, 3),
                          "\np = ", signif(p, 3)),
           hjust = 1.2, vjust = 1.5, size = 5, fontface = "bold") +
  theme_classic() +
  theme(text = element_text(face = "bold", size = 21)) +
  labs(
    x = "Dif. HC vs LC contrast - amygdala",
    y = "Waist circumference difference"
  )
pl3

ggsave(pl3, filename = 'SupplemetaryFigure4_C.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl3, filename = 'SupplemetaryFigure4_C.png', width = 7, height = 5, device = 'png')
ggsave(pl3, filename = 'SupplemetaryFigure4_C.jpg', width = 7, height = 5, device = 'jpeg')

##### Combine 3 plots into Supplementary Figure 4 #####
plots <- ggarrange(pl1, pl2, pl3,
                   labels = c("A", "B", "C"),
                   ncol = 2, nrow = 2)
plots

plots <- annotate_figure(plots, top = text_grob("Correlations between fMRI ROI differences and metabolic parameters",
                                                color = "black", face = "bold", size = 20))

ggsave(plots, filename = 'SupplemetaryFigure4.pdf', width = 14, height = 12, device = 'pdf')
ggsave(plots, filename = 'SupplemetaryFigure4.png', width = 14, height = 12, device = 'png')
ggsave(plots, filename = 'SupplemetaryFigure4.jpg', width = 14, height = 12, device = 'jpeg')


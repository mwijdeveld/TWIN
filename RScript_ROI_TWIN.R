rm(list=ls())

##### Install needed packages #####
install.packages("reticulate")
install.packages("phyloseq")
install.packages("ggplot2")
install.packages("vegan")
install.packages("xlsx")
install.packages("ape")
install.packages("dplyr")
install.packages("data.table")
install.packages("readxl")
install.packages("ggthemes")
install.packages("rio")
install.packages("ggpubr")
install.packages("ggsci")
install.packages("foreign")
install.packages("devtools")
install.packages("tidyr")
install.packages("rlang")
install.packages("digest")
install.packages("DescTools")
install.packages("splines")
install.packages("tidyverse")
install.packages("nlme")
install.packages("splines")
install.packages("grid")
install.packages("tableone")
install.packages("Hmisc")
install.packages("xgboost")
install.packages("abjutils")
install.packages("corrplot")
install.packages("tableone")
install.packages("survey")
install.packages("scales")
install.packages("plyr")
install.packages("reshape2")
install.packages("png")
install.packages("grid")

##### Load needed packages #####
library("reticulate")
library("phyloseq")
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
library("tableone")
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

##### Set correct working directory #####
getwd()
roipath <- ("L:/basic/divi/Projects/apraise/Other_Projects/Twin/Studie1/")
setwd(roipath)

##### Import dataset #####
ROI <- rio :: import("Twin_sample_ROI.xlsx")
ROI_select <- ROI[, 9:80] #72 kolommen = 12 ROIs over 6 contrasten (3 per taak)
ASV <- rio :: import("OTU_Twin_model.xlsx")
data <- rio :: import("Combined_Dataset.xlsx")
Dif <- rio :: import("Difference_analysis.xlsx")

ROI$Group[ROI$Group==0] <- 'Lean Twin'
ROI$Group[ROI$Group==1] <- 'Heavy Twin'

ROI_select$Twinpair <- as.character(ROI$Twinpair)
ROI_select$BMI_difference <- ROI$BMI_difference
comps <- list(c('Lean Twin', 'Heavy Twin'))
ROI_select$Group <- ROI$Group
ROI_select$Group <- as.factor(ROI_select$Group)
ROI_select <- ROI_select[-c(15, 16, 27, 28),]# delete 4 subs for task-pict
ROI_select <- ROI_select[-c(1, 2, 9, 10, 15, 16, 23, 24, 25, 26, 27, 28),]# delete 11 subs for task-taste + sub-26
conditions <- colnames(ROI_select)

data_sel <- data %>% filter(!Twinpair %in% '15')

##### Bereken correlaties van main effect (geen dif) #####
cor.test(data$Otu00204, data$FvsNF_bil_caudate, method = 'pearson')
cor.test(data$Otu00204, data$FvsNF_bil_caudate + data$BMI, method = 'pearson')
cor.test(data$Otu00204, data$HCvsLC_bil_caudate, method = 'pearson')
cor.test(data$Otu00204, data$HCvsLC_bil_caudate + data$BMI, method = 'pearson')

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

##### Boxplots plaatjes, nog afmaken #####
# To do: 1. ggtitle veranderen #
# To do: 2. herhaal zonder geschrapte subs voor slokjes en plaatjes
for(i in 1:ncol(ROI_select[,1:72])){
  positie <- ROI_select[, i]
  conditions <- as.data.frame(colnames(ROI_select[,1:72]))
  title <- colnames(ROI_select)[i]
  #dir.create(title)
  pl <- ggplot(ROI_select, aes(x=Group, y=positie))+
    geom_boxplot(aes(color = Group), outlier.colour = NA, show.legend = F, fatten = 1, lwd = 1.2)+
    geom_jitter(aes(fill = Group), shape=21, color='black', position = position_jitter(width = 0.2, height = 0))+
    theme_Publication()+
    stat_compare_means(comparisons = comps, paired = T, method = 't.test')+
    #xlab('Lean vs heavy twin')+
    ylab('BOLD signal change [%]')+
    ggtitle(colnames(ROI_select)[i])+
    scale_color_manual(values=c("#0072B599", "#20854E99"))+
    scale_fill_manual(values=c("#0072B599", "#20854E99"))
  ggsave (filename = paste0("Boxplot_",colnames(ROI_select)[i],"_adj.png"), pl, width = 7, height = 5, device = 'png')
  ggsave (filename = paste0("Boxplot_",colnames(ROI_select)[i],"_adj.jpg"), pl, width = 7, height = 5, device = 'jpg')
  ggsave (filename = paste0("Boxplot_",colnames(ROI_select)[i],"_adj.pdf"), pl, width = 7, height = 5, device = 'pdf')
}

##### Paired plots, nog afmaken #####
# To do: 1. ggtitle veranderen #
# To do: 2. herhaal zonder geschrapte subs voor slokjes en plaatjes
for(i in 1:ncol(ROI_select[,1:72])){
  positie <- ROI_select[, i]
  conditions <- as.data.frame(colnames(ROI_select[,1:72]))
  title <- colnames(ROI_select)[i]
  #dir.create(title)
  pl <- ggplot(ROI_select, aes(x=Group, y=positie))+
    geom_point(aes(col=Group), size=1.5)+
    geom_line(aes(col='grey', group=Twinpair), size=1)+
    theme_Publication()+
    stat_compare_means(comparisons = comps, paired = T, method = 't.test')+
    xlab('Group')+
    ylab('BOLD signal change [%]')+
    ggtitle(colnames(ROI_select)[i])+
    scale_color_manual(values=c("grey", "#0072B599", "#20854E99"))+
    scale_fill_manual(values=c("grey", "#0072B599", "#20854E99"))
  pl
  ggsave (filename = paste0("PairedPlot_",colnames(ROI_select)[i],".png"), pl, width = 7, height = 5, device = 'png')
  ggsave (filename = paste0("PairedPlot_",colnames(ROI_select)[i],".jpg"), pl, width = 7, height = 5, device = 'jpg')
  ggsave (filename = paste0("PairedPlot_",colnames(ROI_select)[i],".pdf"), pl, width = 7, height = 5, device = 'pdf')
}

##### loop through all contrasts and regions, store p-value and t-statistic #####
Group <- ROI_select$Group
vals <- numeric(length=(ncol(ROI_select[,1:72])))    #empty numeric pvals variable
names(pvals) <- names(ROI_select[,1:72])            #name headers in variable by ASVs
pvals[] <- NA                             #empty variable
                          #create identical varibale for rhos

# parametrisch getoetst, verander ROI_select obv pict vs taste #
for(i in 1:ncol(ROI_select[,1:72])){
  positie <- ROI_select[, i]
  t <- t.test(positie ~ Group, paired = FALSE)
  pvals[i] <- t$p.value
  tvals[i] <- t$statistic
}

res <- as.data.frame(pvals)
names(res) <- 'p_value'
res$t_value <- tvals
res$condition <- colnames(ROI_select[,1:72])
res <- res %>% select(condition, t_value, p_value)
rio::export(res, file.path(roipath, 't.test_taste_unpaired.xlsx'))

# nonparametrisch getoetst, verander ROI_select obv pict vs taste #
for(i in 1:ncol(ROI_select[,1:36])){
  positie <- ROI_select[, i]
  t <- wilcox.test(positie ~ Group, paired = FALSE, na.rm=TRUE)
  pvals[i] <- t$p.value
}

res <- as.data.frame(pvals)
names(res) <- 'p_value'
res$condition <- colnames(ROI_select[,1:36])
res <- res %>% select(condition, p_value)
head(res) # Tot nu toe kloppen de resultaten
rio::export(res, file.path(roipath, 'wilcox.test_pict_unpaired.xlsx'))

Lean <- ROI_select$AntChocvsAntSal_bil_amygdala[ROI_select$Group=="Lean Twin"]
Heavy <- ROI_select$AntChocvsAntSal_bil_amygdala[ROI_select$Group=="Heavy Twin"]

# shapiro toets PICT per groep per conditie per regio, verander indien nodig #
dim(ROI_select)
# For lean group
ROI_select <- ROI_select[c(1,3,5,7,9,11,13,15,17,19,21,23,25,27),1:36]
# For heavy group
ROI_select <- ROI_select[c(2,4,6,8,10,12,14,16,18,20,22,24,26,28),1:36]
##### loop through all contrasts and regions, store p-value and t-statistic #####
Group <- ROI_select$Group
pvals <- numeric(length=ncol(ROI_select[,1:36]))    #empty numeric pvals variable
names(pvals) <- names(ROI_select[,1:36])            #name headers in variable by ASVs
pvals[] <- NA                             #empty variable

res <- as.data.frame(pvals)
names(res) <- 'p_value'
res$condition <- colnames(ROI_select[,1:36])
res <- res %>% select(condition, p_value)
head(res) # Tot nu toe kloppen de resultaten
rio::export(res, file.path(roipath, 't.test_Heavy_pict.xlsx'))
rio::export(res, file.path(roipath, 't.test_Lean_taste.xlsx'))
rio::export(res, file.path(roipath, 't.test_Heavy_taste.xlsx'))

########## Begin verschilanalyse ##########
ggplotRegression <- function (fit) {
  
  require(ggplot2)
  
  ggplot(fit$model, aes_string(x = names(fit$model)[6], y = names(fit$model)[1])) + 
    geom_point() +
    stat_smooth(method = "lm", col = "red") #+
    #labs(title = paste("Adj R2 = ",signif(summary(fit)$adj.r.squared, 5),
                      # "Intercept =",signif(fit$coef[[1]],5 ),
                      # " Slope =",signif(fit$coef[[2]], 5),
                      # " P =",signif(summary(fit)$coef[2,4], 5)))
}

Verschil_invsimp <- (data$invsimpson[data$Group=="1"])-(data$invsimpson[data$Group=="0"])
Verschil_amyg <- (data$HCvsLC_bil_amygdala[data$Group=="1"])-(data$HCvsLC_bil_amygdala[data$Group=="0"])

# Add differences in ASV abundance
ASV_select <- ASV[,6:284]
pvals <- numeric(length=(ncol(ROI_select))) #empty numeric pvals variable
names(pvals) <- names(try)            #name headers in variable by ASVs
pvals[] <- NA #empty variable
tvals <- pvals #create identical varibale for t values

# Convert group to factor
data$Group[data$Group==0] <- 'Lean Twin'
data$Group[data$Group==1] <- 'Heavy Twin'
data$Group <- as.factor(data$Group)

for (i in 1:ncol(try[,1:279])){
  positie <- try[, i]
  t <- wilcox.test(positie ~ try$Group, paired = FALSE)
  pvals[i] <- t$p.value
  tvals[i] <- t$statistic
}

res <- as.data.frame(pvals)
names(res) <- 'p_value'
res$t_value <- tvals
res$ASV <- colnames(try)
res <- res %>% select(ASV, t_value, p_value)
res$p_value_adjusted <- p.adjust(res$p_value, method = 'BH')
res$Sigificant_not_adjusted <- res$p_value < 0.05
res$Sigificant_after_adjusting <- res$p_value_adjusted < 0.05
#rio :: export(res, file.path(roipath, 'ASV_significance_unpaired.xlsx'))
#rio :: export(res, file.path(roipath, 'ASV_significance_nonparametric_unpaired.xlsx'))

setwd('Notes/P-waardes per ASV opgeslagen/')
for_plot <- rio::import("ASV_significance.xlsx")
# Create significance plot for top 20 ASVs
for_plot$Group[for_plot$p_value_adjusted < 0.05] <- 'Unsig'
for_plot$Group[for_plot$p_value_adjusted > 0.05] <- 'Sig'
pl <- ggplot(for_plot[1:20,], aes(x=ASV, y=-log10(p_value)))+
  geom_jitter(aes(fill = Group), shape=21, color='black', position = position_jitter(width = 0.2, height = 0))+
  theme_Publication()+
  xlab('OTU')+
  ylab('-log10(p-value)')+
  ggtitle("Most divergent ASVs between Lean and Heavy twin")+
  scale_color_manual(values = c(pal_nejm()(2)[2],pal_nejm()(2)[1]))+
  scale_fill_manual(values = c(pal_nejm()(2)[2],pal_nejm()(2)[1]))+
  theme(legend.position="none")
pl
pl <- pl+theme(axis.text.x = element_text(angle = 40, size = 5))
Henk <- -log10(0.05)
pl <- pl+geom_hline(yintercept = Henk, linetype = "dashed")

ggsave(pl, filename = 'Significance_ASV_difference_paired.pdf', width = 8, height = 5, device = 'pdf')
ggsave(pl, filename = 'Significance_ASV_difference_paired.png', width = 8, height = 5, device = 'png')
ggsave(pl, filename = 'Significance_ASV_difference_paired.jpg', width = 8, height = 5, device = 'jpeg')


# Create significance plot for top 24 ASVs
for_plot$Group[for_plot$p_value_adjusted < 0.05] <- 'Unsig'
for_plot$Group[for_plot$p_value_adjusted > 0.05] <- 'Sig'
pl <- ggplot(for_plot[1:24,], aes(x=ASV, y=-log10(p_value)))+
  geom_jitter(aes(fill = Group), shape=21, color='black', position = position_jitter(width = 0.2, height = 0))+
  theme_Publication()+
  xlab('OTU')+
  ylab('-log10(p-value)')+
  ggtitle("Most divergent OTUs between Lean and Heavy co-twin")+
  scale_color_manual(values = c(pal_nejm()(2)[2],pal_nejm()(2)[1]))+
  scale_fill_manual(values = c(pal_nejm()(2)[2],pal_nejm()(2)[1]))+
  theme(legend.position="none")
pl
pl <- pl+theme(axis.text.x = element_text(angle = 40, size = 5))
Henk <- -log10(0.05)
pl <- pl+geom_hline(yintercept = Henk, linetype = "dashed")

ggsave(pl, filename = 'Significance_ASV_difference_paired_top24.pdf', width = 8, height = 5, device = 'pdf')
ggsave(pl, filename = 'Significance_ASV_difference_paired_top24.png', width = 8, height = 5, device = 'png')
ggsave(pl, filename = 'Significance_ASV_difference_paired_top24.jpg', width = 8, height = 5, device = 'jpeg')

##### Create linear model #####
LM <- lm(mydf$OTU00204 ~ mydf$Verschil_amyg, data=mydf)
summary(LM) #not significant, therefore no need to correct further.
LM_C1 <- lm(mydf$OTU00204 ~ mydf$Verschil_amyg + mydf$Age + mydf$BMI_difference)
summary(LM_C1) #not relevant, but also not significant

##### Create linear model for verschilanalyse #####
LM <- lm(mydf$Verschil_invsimp ~ mydf$Verschil_amyg, data=data)
summary(LM) #not significant, therefore no need to correct further.
LM_C1 <- lm(mydf$Verschil_invsimp ~ mydf$Verschil_amyg + mydf$Age + mydf$BMI_difference)
summary(LM_C1) #not relevant, but also not significant

pl <- ggplot(LM$model, aes_string(x = LM$model$`mydf$OTU00204`, y = LM$model$`mydf$Verschil_amyg`))+
  geom_point()+
  stat_smooth(method = "lm", col = "red")+
  theme_Publication()
pl

pl <- pl+labs(title = paste("Adj R2 = ",signif(summary(LM)$adj.r.squared, 5),
                      "Intercept =",signif(LM$coef[[1]],5 ),
                      " Slope =",signif(LM$coef[[2]], 5),
                      " P =",signif(summary(LM)$coef[2,4], 5)))
pl <- pl + labs(x = "Difference in Otu00204 abundance", y = "Amygdala BOLD signal difference")

ggsave(pl, filename = 'Verschil_OTU00204_HCvsLC_bil_amyg.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl, filename = 'Verschil_OTU00204_HCvsLC_bil_amyg.png', width = 7, height = 5, device = 'png')
ggsave(pl, filename = 'Verschil_OTU00204_HCvsLC_bil_amyg.jpg', width = 7, height = 5, device = 'jpeg')

##### Pogingen corplots #####
colnames(data)
# Change into ROIs contrasten van belang
# Aangepast op verzoek van Richard, alleen pict #
bil_use <- data[,c(29, 32, 35, 38, 41, 44, 47, 50)]

# Change into ASVs van belang
# Aangepast op verzoek van Richard, alleen sign 14, op volgorde #
ASVs_use <- data[,c(232, 346, 277, 155, 219, 218, 194, 195, 256, 234, 262, 351, 168, 99)]
colnames(ASVs_use)

res <- data.frame(matrix(NA, nrow = 16, ncol = 14))
ASVs_use$Rand <- data$Rand

##### Werkt allemaal niet, morgen opnieuw proberen #########################
colnames(Dif)
# Dif_ROI <- Dif[,5:28]
Dif_ROI <- Dif[,11:34]
# Dif_ASV <- Dif[,29:52]
Dif_ASV <- Dif[,35:58]

pvals <- numeric(length=(ncol(Dif_ROI)))    #empty numeric pvals variable
names(pvals) <- names(Dif_ROI)            #name headers in variable by ASVs
pvals[] <- NA #empty variable
rhos <- pvals
cor.test(Dif$Fat_per_diff, Dif$FvsNF_amygdala, method = 'pearson')
cor.test(Dif$FvsNF_amygdala, Dif$Fat_per_diff, method = 'pearson')

pvals <- numeric(length=(ncol(Dif_ASV)))    #empty numeric pvals variable
names(pvals) <- names(Dif_ASV)            #name headers in variable by ASVs
pvals[] <- NA #empty variable
rhos <- pvals

for (i in 1:ncol(Dif_ASV)){
  pvals <- numeric(length=(ncol(Dif_ASV)))    #empty numeric pvals variable
  names(pvals) <- names(Dif_ASV)            #name headers in variable by ASVs
  pvals[] <- NA #empty variable
  rhos <- pvals
  for (x in 1:ncol(Dif_ROI)){
    positie <- Dif_ASV[, i]
    region <- Dif_ROI[, x]
    t <- cor.test(positie, region, method = 'spearman', exact = FALSE, na.action("complete.obs"))
    pvals[x] <- t$p.value
    rhos[x] <- t$estimate
    res <- as.data.frame(pvals)
    names(res) <- 'p_value'
    res$rho <- rhos
    res$region <- colnames(Dif_ROI)
    res <- res %>% select(rho, p_value)
  }
  rio::export(res, file.path(roipath, paste0("Correlation_",colnames(Dif_ASV)[i],".xlsx")))
}

pvals <- numeric(length=(ncol(Dif_ROI)))    #empty numeric pvals variable
names(pvals) <- names(Dif_ROI)            #name headers in variable by ASVs
pvals[] <- NA #empty variable
rhos <- pvals

for (i in 1:ncol(Dif_ROI)){
  positie <- Dif_ROI[, i]
  t <- cor.test(positie, Dif$BMI_diff, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ROI)){
  positie <- Dif_ROI[, i]
  t <- cor.test(Dif$BMI_diff, positie, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ASV)){
  positie <- Dif_ASV[, i]
  t <- cor.test(positie, Dif$BMI_diff, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ASV)){
  positie <- Dif_ASV[, i]
  t <- cor.test(Dif$BMI_diff, positie, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ROI)){
  positie <- Dif_ROI[, i]
  t <- cor.test(positie, Dif$Fat_per_diff, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ROI)){
  positie <- Dif_ROI[, i]
  t <- cor.test(Dif$Fat_per_diff, positie, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ASV)){
  positie <- Dif_ASV[, i]
  t <- cor.test(positie, Dif$Fat_per_diff, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ASV)){
  positie <- Dif_ASV[, i]
  t <- cor.test(Dif$Fat_per_diff, positie, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ROI)){
  positie <- Dif_ROI[, i]
  t <- cor.test(positie, Dif$WHRatio_diff, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ROI)){
  positie <- Dif_ROI[, i]
  t <- cor.test(Dif$WHRatio_diff, positie, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ASV)){
  positie <- Dif_ASV[, i]
  t <- cor.test(positie, Dif$WHRatio_diff, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ASV)){
  positie <- Dif_ASV[, i]
  t <- cor.test(Dif$WHRatio_diff, positie, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ROI)){
  positie <- Dif_ROI[, i]
  t <- cor.test(positie, Dif$Waist_diff, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ROI)){
  positie <- Dif_ROI[, i]
  t <- cor.test(Dif$Waist_diff, positie, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ASV)){
  positie <- Dif_ASV[, i]
  t <- cor.test(positie, Dif$Waist_diff, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

for (i in 1:ncol(Dif_ASV)){
  positie <- Dif_ASV[, i]
  t <- cor.test(Dif$Waist_diff, positie, method = 'pearson', exact = FALSE, na.action("complete.obs"))
  pvals[i] <- t$p.value
  rhos[i] <- t$estimate
}

res <- as.data.frame(pvals)
names(res) <- 'p_value'
res$rho <- rhos
res$ASV <- colnames(Dif_ASV)
res <- res %>% select(ASV, rho, p_value)
rio :: export(res, 'Correlations_Waist_Dif_ASVs.xlsx')

##### Werkt allemaal niet, morgen opnieuw proberen ######################### TIP: regel 449
# Create corplots, first for entire dataset #
dat.cor <- cor(bil_use[,1:16], ASVs_use[,1:14], use = "complete.obs", method = "spearman")
# Aangepast op verzoek Richard
dat.cor <- cor(bil_use[,1:8], ASVs_use[,1:14], use = "complete.obs", method = "spearman")
colnames(Dif)

# Then for difference analysis #
Dif <- Dif[,]
# Aangepast op verzoek van Richard alleen Pict
dat.cor <- cor(Dif[,c(15:22)], Dif[,c(35, 36, 37, 38, 41, 42, 43, 44, 45, 46, 47, 48, 39, 40)], method = "spearman", use = "complete.obs")
colnames(dat.cor)
rownames(dat.cor)
# Choose transposed or regular, depending on what you prefer #
dat.cor.t <- t(dat.cor)

colnames(bil_use)
colnames(ASVs_use)

# In the case of entire dataset (no difference), no transposing needed
corrplot(as.matrix(dat.cor), tl.col = "black", tl.cex = 0.5, tl.offset = 0.3)
corrplot(as.matrix(dat.cor), tl.col = "black", tl.cex = 0.5, tl.offset = 0.3, insig = "p-value")
corrplot(as.matrix(dat.cor), method = "circle", addrect = 1, tl.col = "black", tl.cex = 1.0, tl.offset = 0.3, insig = "p-value")

pl <- corrplot(as.matrix(dat.cor), tl.col = "black", tl.cex = 1, tl.offset = 0.3, insig = "p-value")

corplot_afk <- { corrplot(as.matrix(dat.cor), method = "circle", tl.col = "black", tl.cex = 1.0, tl.offset = 0.3, insig = "p-value")
  recordPlot()
}

##### Poging om kleuren van tekst laatste 2 cols aan te passen #####
corrplot(as.matrix(dat.cor), method = "circle", addrect = 1, tl.col = "white", tl.cex = 1.0, tl.offset = 0.3, insig = "p-value")

pl <- corrplot(as.matrix(dat.cor), tl.col = "white", tl.cex = 1, tl.offset = 0.3, insig = "p-value")

n_labels <- ncol(dat.cor)  # Aantal labels
x_colors <- rep("black", n_labels)  # Standaard zwart
x_colors[(n_labels-1):n_labels] <- "red"  # Laatste twee rood

# Corrplot aanroep
corrplot(
  as.matrix(dat.cor),
  method = "circle",
  addrect = 1,
  tl.col = x_colors,
  tl.cex = 1.0,
  tl.offset = 0.3,
  insig = "p-value"
)

mtext(
  "Visual food task",       # Tekst van het label
  side = 2,                 # Plaats aan de linkermarge (2 = linkerzijde)
  line = 2.7,                 # Afstand van de plot (aangepast naar behoefte)
  cex = 1.8,                # Tekstgrootte (aanpasbaar)
  las = 0                   # Oriëntatie van de tekst (0 = verticaal)
)
##### 5-12-2024 Hier verder #####

# Exported manally, since ggsave did not work #

# Attempt to add pvals
setwd('Notes/P-waardes per ASV opgeslagen/')
p.matrix <- rio :: import('P_Matrix.xlsx')
p.matrix[,1] -> rownames(p.matrix)
p.matrix <- p.matrix[,-1]

##### Het lukt allemaal niet zo goed, poging p matrix #####
pvals <- numeric(length=(ncol(bil_use[,1:24])))    #empty numeric pvals variable
names(pvals) <- names(bil_use)            #name headers in variable by ASVs
pvals[] <- NA #empty variable
rhos <- pvals

for (i in 1:ncol(ASVs_use)){
  pvals <- numeric(length=(ncol(bil_use)))    #empty numeric pvals variable
  names(pvals) <- names(bil_use)            #name headers in variable by ASVs
  pvals[] <- NA #empty variable
  rhos <- pvals
  for (x in 1:ncol(bil_use)){
    positie <- ASVs_use[, 20]
    region <- bil_use[, x]
    t <- cor.test(positie, region, method = 'spearman', exact = FALSE, na.action("complete.obs"))
    pvals[x] <- t$p.value
    rhos[x] <- t$estimate
    res <- as.data.frame(pvals)
    names(res) <- 'p_value'
    res$rho <- rhos
    res$region <- colnames(bil_use)
    res <- res %>% select(rho, p_value)
  }
  rio::export(res, file.path(roipath, paste0("Correlation_",colnames(ASVs_use)[20],".xlsx")))
}

##### Het lukt allemaal niet zo goed, poging p matrix voor pearson correlaties #####
Use <- Dif[,6:53]
bil_use <- Use[,1:24]
ASVs_use <- Use[,25:48]

pvals <- numeric(length=(ncol(bil_use[,1:24])))    #empty numeric pvals variable
names(pvals) <- names(bil_use)            #name headers in variable by ASVs
pvals[] <- NA #empty variable
rhos <- pvals

for (i in 1:ncol(ASVs_use)){
  pvals <- numeric(length=(ncol(bil_use)))    #empty numeric pvals variable
  names(pvals) <- names(bil_use)            #name headers in variable by ASVs
  pvals[] <- NA #empty variable
  rhos <- pvals
  for (x in 1:ncol(bil_use)){
    positie <- ASVs_use[, i]
    region <- bil_use[, x]
    t <- cor.test(positie, region, method = 'pearson', na.action("complete.obs"))
    pvals[x] <- t$p.value
    rhos[x] <- t$estimate
    res <- as.data.frame(pvals)
    names(res) <- 'p_value'
    res$rho <- rhos
    res$region <- colnames(bil_use)
    res <- res %>% select(rho, p_value)
  }
  rio::export(res, file.path(roipath, paste0("Correlation_",colnames(ASVs_use)[i],".xlsx")))
}
# *** Continue here *** #

##### Poging alle corplots te maken #####
# Probeer te loopen indien gelukt #
cor.test(Dif$Otu00443, Dif$AntChocvsAntSal_amygdala, method = "spearman", exact = FALSE, na.action="na.omit")
t <- cor.test(Dif$Otu00135, Dif$AntChocvsAntSal_amygdala + Dif$Age + Dif$BMI_diff, method = "spearman", exact = FALSE)

LM <- lm(Dif$Otu00135 ~ Dif$AntChocvsAntSal_amygdala + Dif$Age + Dif$BMI, data=Dif)
pl <- ggplot(LM$model, aes_string(x = LM$model$`Dif$Otu00135`, y = LM$model$`Dif$AntChocvsAntSal_amygdala`))+
  geom_point()+
  stat_smooth(method = "lm", col = "blue")+
  theme_Publication()
pl

pl <- pl+labs(title = paste("Rho =", signif(t$estimate),
                            "S-statistic =", signif(t$statistic),
                            "P = ", signif(t$p.value)))

pl <- pl+xlab("OTU00135 abundance")+
  ylab("AntChocvsAntSal_bil_amygdala BOLD signal change [%]")

LM <- lm(Dif$Otu00564 ~ Dif$HCvsLC_amygdala, data=Dif)
LM <- lm(Dif$Otu00564 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00564 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00564 ~ Dif$HCvsNF_insula, data=Dif)
LM <- lm(Dif$Otu00564 ~ Dif$HCvsNF_insula + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00564 ~ Dif$HCvsNF_insula + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00323 ~ Dif$HCvsLC_amygdala, data=Dif)
LM <- lm(Dif$Otu00323 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00323 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00095 ~ Dif$HCvsLC_amygdala, data=Dif)
LM <- lm(Dif$Otu00095 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00095 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00095 ~ Dif$HCvsLC_caudate, data=Dif)
LM <- lm(Dif$Otu00095 ~ Dif$HCvsLC_caudate + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00095 ~ Dif$HCvsLC_caudate + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00095 ~ Dif$HCvsNF_caudate, data=Dif)
LM <- lm(Dif$Otu00095 ~ Dif$HCvsNF_caudate + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00095 ~ Dif$HCvsNF_caudate + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00173 ~ Dif$HCvsLC_caudate, data=Dif)
LM <- lm(Dif$Otu00173 ~ Dif$HCvsLC_caudate + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00173 ~ Dif$HCvsLC_caudate + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00173 ~ Dif$HCvsNF_caudate, data=Dif)
LM <- lm(Dif$Otu00173 ~ Dif$HCvsNF_caudate + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00173 ~ Dif$HCvsNF_caudate + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_amygdala, data=Dif)
LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_caudate, data=Dif)
LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_caudate + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_caudate + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_insula, data=Dif)
LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_insula + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_insula + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_putamen, data=Dif)
LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_putamen + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_putamen + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00135 ~ Dif$HCvsLC_amygdala, data=Dif)
LM <- lm(Dif$Otu00135 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00135 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00135 ~ Dif$HCvsNF_caudate, data=Dif)
LM <- lm(Dif$Otu00135 ~ Dif$HCvsNF_caudate + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00135 ~ Dif$HCvsNF_caudate + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00135 ~ Dif$HCvsNF_insula, data=Dif)
LM <- lm(Dif$Otu00135 ~ Dif$HCvsNF_insula + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00135 ~ Dif$HCvsNF_insula + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00136 ~ Dif$HCvsLC_amygdala, data=Dif)
LM <- lm(Dif$Otu00136 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00136 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00136 ~ Dif$HCvsLC_putamen, data=Dif)
LM <- lm(Dif$Otu00136 ~ Dif$HCvsLC_putamen + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00136 ~ Dif$HCvsLC_putamen + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00136 ~ Dif$HCvsNF_insula, data=Dif)
LM <- lm(Dif$Otu00136 ~ Dif$HCvsNF_insula + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00136 ~ Dif$HCvsNF_insula + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00596 ~ Dif$HCvsLC_amygdala, data=Dif)
LM <- lm(Dif$Otu00596 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00596 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00596 ~ Dif$HCvsNF_amygdala, data=Dif)
LM <- lm(Dif$Otu00596 ~ Dif$HCvsNF_amygdala + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00596 ~ Dif$HCvsNF_amygdala + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00447 ~ Dif$FvsNF_putamen, data=Dif)
LM <- lm(Dif$Otu00447 ~ Dif$FvsNF_putamen + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00447 ~ Dif$FvsNF_putamen + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00536 ~ Dif$FvsNF_putamen, data=Dif)
LM <- lm(Dif$Otu00536 ~ Dif$FvsNF_putamen + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00536 ~ Dif$FvsNF_putamen + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00022 ~ Dif$HCvsLC_amygdala, data=Dif)
LM <- lm(Dif$Otu00022 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00022 ~ Dif$HCvsLC_amygdala + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00688 ~ Dif$HCvsLC_caudate, data=Dif)
LM <- lm(Dif$Otu00688 ~ Dif$HCvsLC_caudate + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00688 ~ Dif$HCvsLC_caudate + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

LM <- lm(Dif$Otu00688 ~ Dif$HCvsLC_insula, data=Dif)
LM <- lm(Dif$Otu00688 ~ Dif$HCvsLC_insula + Dif$BMI_diff, data=Dif)
LM <- lm(Dif$Otu00688 ~ Dif$HCvsLC_insula + Dif$BMI_diff + Dif$BMI_lean, data=Dif)
summary(LM)

##### Plots z-score correlations for article #####
##### 1. 
LM <- lm(Dif$Otu00095 ~ Dif$HCvsLC_amygdala, data=Dif)
LM
pl1 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$Otu00095`, y = LM$model$`Dif$HCvsLC_amygdala`))+
  geom_point()+
  stat_smooth(method = "lm", col = "red")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl1

t <- cor.test(Dif$Otu00095, Dif$HCvsLC_amygdala)
pl1 <- pl1+labs(title = paste("Rho =", signif(t$estimate, digits = 3),
                            #"S-statistic =", signif(t$statistic, digits = 3),
                            "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl1
pl1 <- pl1+xlab("Dif. OTU00095 abundance")+
  ylab("Dif. HCvsLC amygdala BOLD signal")
pl1

pl1 <- pl1+theme(title = element_text(size = 20))
pl1

ggsave(pl1, filename = 'HCvsLC_amygdala_OTU00095_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl1, filename = 'HCvsLC_amygdala_OTU00095_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl1, filename = 'HCvsLC_amygdala_OTU00095_dif.jpg', width = 7, height = 5, device = 'jpeg')

##### Plots z-score correlations for article #####
##### 2. 
LM <- lm(Dif$Otu00172 ~ Dif$HCvsLC_amygdala, data=Dif)
LM
pl2 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$Otu00172`, y = LM$model$`Dif$HCvsLC_amygdala`))+
  geom_point()+
  stat_smooth(method = "lm", col = "blue")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl2

t <- cor.test(Dif$Otu00172, Dif$HCvsLC_amygdala)
pl2 <- pl2+labs(title = paste("Rho =", signif(t$estimate, digits = 3),
                            #"S-statistic =", signif(t$statistic, digits = 3),
                            "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl2
pl2 <- pl2+xlab("Dif. OTU00172 abundance")+
  ylab("Dif. HCvsLC amygdala BOLD signal")
pl2

pl2 <- pl2+theme(title = element_text(size = 20))
pl2

ggsave(pl2, filename = 'HCvsLC_amygdala_OTU00172_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl2, filename = 'HCvsLC_amygdala_OTU00172_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl2, filename = 'HCvsLC_amygdala_OTU00172_dif.jpg', width = 7, height = 5, device = 'jpeg')

##### Plots z-score correlations for article #####
##### 3. 
LM <- lm(Dif$Otu00136 ~ Dif$HCvsLC_amygdala, data=Dif)
LM
pl3 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$Otu00136`, y = LM$model$`Dif$HCvsLC_amygdala`))+
  geom_point()+
  stat_smooth(method = "lm", col = "blue")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl3

t <- cor.test(Dif$Otu00136, Dif$HCvsLC_amygdala)
pl3 <- pl3+labs(title = paste("Rho =", signif(t$estimate, digits = 3),
                            #"S-statistic =", signif(t$statistic, digits = 3),
                            "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl3
pl3 <- pl3+xlab("Dif. OTU00136 abundance")+
  ylab("Dif. HCvsLC amygdala BOLD signal")
pl3

pl3 <- pl3+theme(title = element_text(size = 20))
pl3

ggsave(pl3, filename = 'HCvsLC_amygdala_OTU00136_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl3, filename = 'HCvsLC_amygdala_OTU00136_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl3, filename = 'HCvsLC_amygdala_OTU00136_dif.jpg', width = 7, height = 5, device = 'jpeg')


plots <- ggarrange(pl1, pl2, pl3,
                   labels = c("A", "B", "C"),
                   ncol = 3, nrow = 1)
plots

plots1 <- ggarrange(pl1, pl2, pl3,
                   labels = c("A", "B", "C"),
                   ncol = 1, nrow = 3)
plots1

plots2 <- ggarrange(pl1, pl2, pl3,
                    labels = c("A", "B", "C"),
                    ncol = 2, nrow = 2)
plots2

plots2 <- annotate_figure(plots2, top = text_grob("Correlations between OTU abundance differences and central amygdala response",
                                                color = "black", face = "bold", size = 22))


ggsave(plots, filename = 'HCvsLC_amygdala_Combined_dif.pdf', width = 24, height = 5, device = 'pdf')
ggsave(plots, filename = 'HCvsLC_amygdala_Combined_dif.png', width = 24, height = 5, device = 'png')
ggsave(plots, filename = 'HCvsLC_amygdala_Combined_dif.jpg', width = 24, height = 5, device = 'jpeg')

ggsave(plots1, filename = 'HCvsLC_amygdala_Combined_dif_1col.pdf', width = 7, height = 18, device = 'pdf')
ggsave(plots1, filename = 'HCvsLC_amygdala_Combined_dif_1col.png', width = 7, height = 18, device = 'png')
ggsave(plots1, filename = 'HCvsLC_amygdala_Combined_dif_1col.jpg', width = 7, height = 18, device = 'jpeg')

ggsave(plots2, filename = 'HCvsLC_amygdala_Combined_dif_2col.pdf', width = 14, height = 12, device = 'pdf')
ggsave(plots2, filename = 'HCvsLC_amygdala_Combined_dif_2col.png', width = 14, height = 12, device = 'png')
ggsave(plots2, filename = 'HCvsLC_amygdala_Combined_dif_2col.jpg', width = 14, height = 12, device = 'jpeg')

##### Plots OTU correlations with metabolic outcomes for article #####
##### 1. 
LM <- lm(Dif$Otu00095 ~ Dif$BMI_diff, data=Dif)
LM
pl4 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$Otu00095`, y = LM$model$`Dif$BMI_diff`))+
  geom_point()+
  stat_smooth(method = "lm", col = "blue")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl4

t <- cor.test(Dif$Otu00095, Dif$BMI_diff)
pl4 <- pl4+labs(title = paste("Rho =", signif(t$estimate, digits = 4),
                              #"S-statistic =", signif(t$statistic, digits = 3),
                              "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl4
pl4 <- pl4+xlab("Dif. OTU00095 abundance")+
  ylab("BMI difference")
pl4

pl4 <- pl4+theme(title = element_text(size = 20))
pl4

ggsave(pl4, filename = 'OTU00095_BMI_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl4, filename = 'OTU00095_BMI_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl4, filename = 'OTU00095_BMI_dif.jpg', width = 7, height = 5, device = 'jpeg')

##### 2. 
LM <- lm(Dif$Otu00136 ~ Dif$BMI_diff, data=Dif)
LM
pl5 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$Otu00136`, y = LM$model$`Dif$BMI_diff`))+
  geom_point()+
  stat_smooth(method = "lm", col = "red")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl5

t <- cor.test(Dif$Otu00136, Dif$BMI_diff)
pl5 <- pl5+labs(title = paste("Rho =", signif(t$estimate, digits = 3),
                              #"S-statistic =", signif(t$statistic, digits = 3),
                              "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl5
pl5 <- pl5+xlab("Dif. OTU00136 abundance")+
  ylab("BMI difference")
pl5

pl5 <- pl5+theme(title = element_text(size = 20))
pl5

ggsave(pl5, filename = 'OTU00136_BMI_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl5, filename = 'OTU00136_BMI_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl5, filename = 'OTU00136_BMI_dif.jpg', width = 7, height = 5, device = 'jpeg')

plots <- ggarrange(pl4, pl5,
                   labels = c("A", "B"),
                   ncol = 2, nrow = 1)
plots

plots <- annotate_figure(plots, top = text_grob("Correlations between OTU abundance differences and BMI difference",
                                                color = "black", face = "bold", size = 22))


ggsave(plots, filename = 'Supplementary_figure1.pdf', width = 12, height = 5, device = 'pdf')
ggsave(plots, filename = 'Supplementary_figure1.png', width = 12, height = 5, device = 'png')
ggsave(plots, filename = 'Supplementary_figure1.jpg', width = 12, height = 5, device = 'jpeg')

##### 3. 
LM <- lm(Dif$Otu00095 ~ Dif$Fat_per_diff, data=Dif)
LM
pl6 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$Otu00095`, y = LM$model$`Dif$Fat_per_diff`))+
  geom_point()+
  stat_smooth(method = "lm", col = "blue")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl6

t <- cor.test(Dif$Otu00095, Dif$Fat_per_diff)
pl6 <- pl6+labs(title = paste("Rho =", signif(t$estimate, digits = 4),
                              #"S-statistic =", signif(t$statistic, digits = 3),
                              "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl6
pl6 <- pl6+xlab("Dif. OTU00095 abundance")+
  ylab("Fat percentage difference")
pl6

pl6 <- pl6+theme(title = element_text(size = 20))
pl6

ggsave(pl6, filename = 'OTU00095_Fat_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl6, filename = 'OTU00095_Fat_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl6, filename = 'OTU00095_Fat_dif.jpg', width = 7, height = 5, device = 'jpeg')

##### 4. 
LM <- lm(Dif$Otu00136 ~ Dif$Fat_per_diff, data=Dif)
LM
pl7 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$Otu00136`, y = LM$model$`Dif$Fat_per_diff`))+
  geom_point()+
  stat_smooth(method = "lm", col = "red")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl7

t <- cor.test(Dif$Otu00136, Dif$Fat_per_diff)
pl7 <- pl7+labs(title = paste("Rho =", signif(t$estimate, digits = 4),
                              #"S-statistic =", signif(t$statistic, digits = 3),
                              "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl7
pl7 <- pl7+xlab("Dif. OTU00136 abundance")+
  ylab("Fat percentage difference")
pl7

pl7 <- pl7+theme(title = element_text(size = 20))
pl7

ggsave(pl7, filename = 'OTU00136_Fat_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl7, filename = 'OTU00136_Fat_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl7, filename = 'OTU00136_Fat_dif.jpg', width = 7, height = 5, device = 'jpeg')

plots <- ggarrange(pl6, pl7,
                   labels = c("A", "B"),
                   ncol = 2, nrow = 1)
plots

plots <- annotate_figure(plots, top = text_grob("Correlations between OTU abundance differences and body fat percentage",
                                                color = "black", face = "bold", size = 22))


ggsave(plots, filename = 'Supplementary_figure2.pdf', width = 12, height = 5, device = 'pdf')
ggsave(plots, filename = 'Supplementary_figure2.png', width = 12, height = 5, device = 'png')
ggsave(plots, filename = 'Supplementary_figure2.jpg', width = 12, height = 5, device = 'jpeg')

##### 5. 
LM <- lm(Dif$Otu00095 ~ Dif$WHRatio_diff, data=Dif)
LM
pl1 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$Otu00095`, y = LM$model$`Dif$WHRatio_diff`))+
  geom_point()+
  stat_smooth(method = "lm", col = "blue")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl1

t <- cor.test(Dif$Otu00095, Dif$WHRatio_diff)
pl1 <- pl1+labs(title = paste("Rho =", signif(t$estimate, digits = 4),
                              #"S-statistic =", signif(t$statistic, digits = 3),
                              "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl1
pl1 <- pl1+xlab("Dif. OTU00095 abundance")+
  ylab("Waist-hip ratio difference")
pl1

pl1 <- pl1+theme(title = element_text(size = 20))
pl1

ggsave(pl1, filename = 'OTU00095_WHRatio_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl1, filename = 'OTU00095_WHRatio_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl1, filename = 'OTU00095_WHRatio_dif.jpg', width = 7, height = 5, device = 'jpeg')

##### 6. 
LM <- lm(Dif$Otu00095 ~ Dif$Waist_diff, data=Dif)
LM
pl2 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$Otu00095`, y = LM$model$`Dif$Waist_diff`))+
  geom_point()+
  stat_smooth(method = "lm", col = "blue")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl2

t <- cor.test(Dif$Otu00095, Dif$Waist_diff)
pl2 <- pl2+labs(title = paste("Rho =", signif(t$estimate, digits = 4),
                              #"S-statistic =", signif(t$statistic, digits = 3),
                              "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl2
pl2 <- pl2+xlab("Dif. OTU00095 abundance")+
  ylab("Waist circumference difference")
pl2

pl2 <- pl2+theme(title = element_text(size = 20))
pl2

ggsave(pl2, filename = 'OTU00095_Waist_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl2, filename = 'OTU00095_Waist_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl2, filename = 'OTU00095_Waist_dif.jpg', width = 7, height = 5, device = 'jpeg')

##### 7. 
LM <- lm(Dif$Otu00136 ~ Dif$Waist_diff, data=Dif)
LM
pl3 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$Otu00136`, y = LM$model$`Dif$Waist_diff`))+
  geom_point()+
  stat_smooth(method = "lm", col = "red")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl3

t <- cor.test(Dif$Otu00136, Dif$Waist_diff)
pl3 <- pl3+labs(title = paste("Rho =", signif(t$estimate, digits = 4),
                              #"S-statistic =", signif(t$statistic, digits = 3),
                              "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl3
pl3 <- pl3+xlab("Dif. OTU00136 abundance")+
  ylab("Waist circumference difference")
pl3

pl3 <- pl3+theme(title = element_text(size = 20))
pl3

ggsave(pl3, filename = 'OTU00136_Waist_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl3, filename = 'OTU00136_Waist_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl3, filename = 'OTU00136_Waist_dif.jpg', width = 7, height = 5, device = 'jpeg')

plots <- ggarrange(pl1, pl2, pl3,
                   labels = c("A", "B", "C"),
                   ncol = 2, nrow = 2)
plots

plots <- annotate_figure(plots, top = text_grob("Correlations between OTU abundance differences and waist-hip ratio and waist circumference",
                                                color = "black", face = "bold", size = 22))


ggsave(plots, filename = 'Supplementary_figure3.pdf', width = 14, height = 12, device = 'pdf')
ggsave(plots, filename = 'Supplementary_figure3.png', width = 14, height = 12, device = 'png')
ggsave(plots, filename = 'Supplementary_figure3.jpg', width = 14, height = 12, device = 'jpeg')
getwd()

##### 9. 
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$BMI_diff, data=Dif)
LM
pl1 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$HCvsLC_amygdala`, y = LM$model$`Dif$BMI_diff`))+
  geom_point()+
  stat_smooth(method = "lm", col = "red")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl1

t <- cor.test(Dif$HCvsLC_amygdala, Dif$BMI_diff)
pl1 <- pl1+labs(title = paste("Rho =", signif(t$estimate, digits = 3),
                              #"S-statistic =", signif(t$statistic, digits = 3),
                              "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl1
pl1 <- pl1+xlab("Dif. HC vs LC contrast - amygdala")+
  ylab("BMI difference")
pl1

pl1 <- pl1+theme(title = element_text(size = 20))
pl1

ggsave(pl1, filename = 'HCvsLC_amygdala_BMI_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl1, filename = 'HCvsLC_amygdala_BMI_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl1, filename = 'HCvsLC_amygdala_BMI_dif.jpg', width = 7, height = 5, device = 'jpeg')

##### 10.
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Fat_per_diff, data=Dif)
LM
pl2 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$HCvsLC_amygdala`, y = LM$model$`Dif$Fat_per_diff`))+
  geom_point()+
  stat_smooth(method = "lm", col = "red")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl2

t <- cor.test(Dif$HCvsLC_amygdala, Dif$Fat_per_diff)
pl2 <- pl2+labs(title = paste("Rho =", signif(t$estimate, digits = 3),
                              #"S-statistic =", signif(t$statistic, digits = 3),
                              "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl2
pl2 <- pl2+xlab("Dif. HC vs LC contrast - amygdala")+
  ylab("Body fat percentage difference")
pl2

pl2 <- pl2+theme(title = element_text(size = 20))
pl2

ggsave(pl2, filename = 'HCvsLC_amygdala_Fat_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl2, filename = 'HCvsLC_amygdala_Fat_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl2, filename = 'HCvsLC_amygdala_Fat_dif.jpg', width = 7, height = 5, device = 'jpeg')

##### 11.
LM <- lm(Dif$HCvsLC_amygdala ~ Dif$Waist_diff, data=Dif)
LM
pl3 <- ggplot(LM$model, aes_string(x = LM$model$`Dif$HCvsLC_amygdala`, y = LM$model$`Dif$Waist_diff`))+
  geom_point()+
  stat_smooth(method = "lm", col = "red")+
  theme_Publication()+
  theme(title = element_text(size = 14))
pl3

t <- cor.test(Dif$HCvsLC_amygdala, Dif$Waist_diff)
pl3 <- pl3+labs(title = paste("Rho =", signif(t$estimate, digits = 3),
                              #"S-statistic =", signif(t$statistic, digits = 3),
                              "P = ", signif(t$p.value, digits = 2)))+
  theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))
pl3
pl3 <- pl3+xlab("Dif. HC vs LC contrast - amygdala")+
  ylab("Waist circumference difference")
pl3

pl3 <- pl3+theme(title = element_text(size = 20))
pl3

ggsave(pl3, filename = 'HCvsLC_amygdala_Waist_dif.pdf', width = 7, height = 5, device = 'pdf')
ggsave(pl3, filename = 'HCvsLC_amygdala_Waist_dif.png', width = 7, height = 5, device = 'png')
ggsave(pl3, filename = 'HCvsLC_amygdala_Waist_dif.jpg', width = 7, height = 5, device = 'jpeg')

plots <- ggarrange(pl1, pl2, pl3,
                   labels = c("A", "B", "C"),
                   ncol = 2, nrow = 2)
plots

plots <- annotate_figure(plots, top = text_grob("Correlations between fMRI ROI differences and metabolic parameters",
                                                color = "black", face = "bold", size = 22))


ggsave(plots, filename = 'Supplementary_figure4.pdf', width = 14, height = 12, device = 'pdf')
ggsave(plots, filename = 'Supplementary_figure4.png', width = 14, height = 12, device = 'png')
ggsave(plots, filename = 'Supplementary_figure4.jpg', width = 14, height = 12, device = 'jpeg')

##### Create combined plots ROI within-pair #####
ROI_select$Group

ROI_select$Group[ROI_select$Group==0] <- 'Lean Twin'
ROI_select$Group[ROI_select$Group==1] <- 'Heavy Twin'
comps <- list(c('Lean Twin', 'Heavy Twin'))
ROI_select
pl1 <- ggplot(ROI_select, aes(x=Group, y=HCvsLC_bil_amygdala))+
  geom_point(aes(col=Group), size=1.5)+
  geom_line(aes(col='grey', group=Twinpair), size=1)+
  theme_Publication()+
  stat_compare_means(comparisons = comps, paired = T, method = 'wilcox.test')+
  xlab('Group')+
  ylab('BOLD signal change [%]')+
  ggtitle('HC vs LC bilateral amygdala')+
  scale_color_manual(values=c("grey", "#0072B599", "#20854E99"))+
  scale_fill_manual(values=c("grey", "#0072B599", "#20854E99"))
pl1

pl2 <- ggplot(ROI_select, aes(x=Group, y=AntChocvsAntSal_bil_amygdala))+
  geom_point(aes(col=Group), size=1.5)+
  geom_line(aes(col='grey', group=Twinpair), size=1)+
  theme_Publication()+
  stat_compare_means(comparisons = comps, paired = T, method = 'wilcox.test')+
  xlab('Group')+
  ylab('BOLD signal change [%]')+
  ggtitle('Stimulus anticipation bilateral amygdala')+
  scale_color_manual(values=c("grey", "#0072B599", "#20854E99"))+
  scale_fill_manual(values=c("grey", "#0072B599", "#20854E99"))
pl2

plots <- ggarrange(pl1, pl2,
                   labels = c("a", "b"),
                   ncol = 2, nrow = 1)
plots

ggsave(plots, filename = 'Paired_plot_sign_combined.pdf', width = 10, height = 5, device = 'pdf')
ggsave(plots, filename = 'Paired_plot_sign_combined.png', width = 10, height = 5, device = 'png')
ggsave(plots, filename = 'Paired_plot_sign_combined.jpg', width = 10, height = 5, device = 'jpeg')
getwd()

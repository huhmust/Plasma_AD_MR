library(data.table)
library(robustbase)
library(tidyverse)
library(RNOmni)
library(xlsx)
set.seed(100)

# ===================================================================================================================
# i) Association between plasma sTREM1 level and AD diagnosis and AD plasma biomarkers: ####
# ===================================================================================================================
setwd("~/PWH/")

input <- read.table("Input_PWH_plasma_sTREM1_AD_association.txt", h = T)
output <- NULL

# AD diagnosis:
input_clean <- input %>% select(sTREM1, Diagnosis, Age, Sex) %>% na.omit
nrow(input_clean)
input_clean$Diagnosis <- factor(input_clean$Diagnosis, levels = c("NC", "AD"))
test <- lmrob(sTREM1 ~ Diagnosis + Age + Sex, data = input_clean, k.max = 2000)
output <- rbind(output, data.frame(Phenotype = "AD vs. CN",
                                   R2 = summary(test)$r.squared,
                                   Estimate = summary(test)$coeff["DiagnosisAD", "Estimate"],
                                   SE = summary(test)$coeff["DiagnosisAD", "Std. Error"],
                                   `T` = summary(test)$coeff["DiagnosisAD", "t value"],
                                   P = summary(test)$coeff["DiagnosisAD", "Pr(>|t|)"]))

# plasma p-tau181:
input_clean <- input %>% select(sTREM1, ptau181, Age, Sex) %>% na.omit 
nrow(input_clean)
test <- lmrob(ptau181 ~ sTREM1 + Age + Sex, data = input_clean, k.max = 2000)
output <- rbind(output, data.frame(Phenotype = "Plasma p-tau181 (pg/mL)",
                                   R2 = summary(test)$r.squared,
                                   Estimate = summary(test)$coeff["sTREM1", "Estimate"],
                                   SE = summary(test)$coeff["sTREM1", "Std. Error"],
                                   `T` = summary(test)$coeff["sTREM1", "t value"],
                                   P = summary(test)$coeff["sTREM1", "Pr(>|t|)"]))

# plasma NfL:
input_clean <- input %>% select(sTREM1, NfL, Age, Sex) %>% na.omit
nrow(input_clean)
test <- lmrob(NfL ~ sTREM1 + Age + Sex, data = input_clean, k.max = 2000)
output <- rbind(output, data.frame(Phenotype = "Plasma NfL (pg/mL)",
                                   R2 = summary(test)$r.squared,
                                   Estimate = summary(test)$coeff["sTREM1", "Estimate"],
                                   SE = summary(test)$coeff["sTREM1", "Std. Error"],
                                   `T` = summary(test)$coeff["sTREM1", "t value"],
                                   P = summary(test)$coeff["sTREM1", "Pr(>|t|)"]))

# MoCA score:
input_clean <- input %>% select(sTREM1, MoCA, Age, Sex, Edu_yr) %>% na.omit
nrow(input_clean)
test <- lmrob(MoCA ~ sTREM1 + Age + Sex + Edu_yr, data = input_clean, k.max = 2000)
output <- rbind(output, data.frame(Phenotype = "MoCA score",
                                   R2 = summary(test)$r.squared,
                                   Estimate = summary(test)$coeff["sTREM1", "Estimate"],
                                   SE = summary(test)$coeff["sTREM1", "Std. Error"],
                                   `T` = summary(test)$coeff["sTREM1", "t value"],
                                   P = summary(test)$coeff["sTREM1", "Pr(>|t|)"]))

# Multiple testing correction:
output$`FDR-adjusted P` <- p.adjust(output$P, "fdr")

# Save output
write.xlsx(output, "Fig2a-d_statistics.xlsx", row.names = F)



# ===================================================================================================================
# ii) Association between sTREM1 PGS and plasma sTREM1 level in validation cohort: ####
# ===================================================================================================================
set.seed(100)
setwd("~/INTERVAL/")

input <- read.table("Input_sTREM1_PGS_validation.txt", h = T) 

# Association analysis between plasma sTREM1 level and sTREM1 polygenic score:
test <- lm(RankNorm(trem1926613) ~ SCORE1_SUM + age + as.factor(sex) + PC1 + PC2 + PC3 + as.factor(duration_blood_processing), data = input)
output <- summary(test)$coeff %>% data.frame
summary(test)$r.squared %>% print

# Calculate the explained variance:
exp_var <- calc.relimp(object = test, type = c("lmg"), rela = F)

png("Fig2f_exp_var.png", h = 12, w = 12, units = "cm", res = 600)
plot(exp_var)
dev.off()

write.xlsx(output, "Fig2e_statistics.xlsx", row.names = T)
write.xlsx(exp_var$lmg, "Fig2f_explained_variance.xlsx", row.names = T)



# ===================================================================================================================
# iii) Association between sTREM1 PGS and amyloid pathology in postmortem brain sections of AD patients: ####
# ===================================================================================================================
setwd("~/UKBBN/")

input <- read.table("Input_UKBBN_amyloid_staining.txt", h = T)
output <- NULL

for (i in c(9:12)){ 
  set.seed(100)
  temp <- input %>% select(IID, AGE, SEX, PMD, PC1, PC2, PC3, SCORE1_SUM, i) %>% na.omit
  test <- lmrob(as.numeric(temp[,9]) ~ SCORE1_SUM + AGE + SEX + PMD + PC1 + PC2 + PC3, data = temp, k.max = 2000)
  output <- rbind(output, data.frame(Phenotype = names(temp[c(9)]),
                                     R2 = summary(test)$r.squared,
                                     Estimate = summary(test)$coeff["SCORE1_SUM", "Estimate"],
                                     SE = summary(test)$coeff["SCORE1_SUM", "Std. Error"],
                                     `T` = summary(test)$coeff["SCORE1_SUM", "t value"],
                                     P = summary(test)$coeff["SCORE1_SUM", "Pr(>|t|)"]))
}

# Multiple testing correction:
output$`FDR-adjusted P` <- p.adjust(output$P, "fdr")

write.xlsx(output, "Fig2hj_SuppleFig1bc_statistics.xlsx", row.names = F)



# ===================================================================================================================
# iv) Association between blood TREM1 transcript expression and plasma sTREM1 protein level: ####
# ===================================================================================================================
setwd("~/PWH_and_Community/")

input <- read.table("Input_blood_sTREM1_protein_and_transcript.txt", h = T)
output <- NULL

# AD patients:
for(i in 6:9){ 
  set.seed(100)
  temp <- input %>% select(Diagnosis, Age, Sex, sTREM1, i) %>% filter(Diagnosis %in% "AD")
  test <- lmrob(sTREM1 ~ scale(temp[,5]) + Age + Sex, data = temp, k.max = 2000)
  output <- rbind(output, data.frame(`Transcript variant` = names(temp[c(5)]),
                                     Group = "AD only",
                                     R2 = summary(test)$r.squared,
                                     Estimate = summary(test)$coeff[2, "Estimate"],
                                     SE = summary(test)$coeff[2, "Std. Error"],
                                     `T` = summary(test)$coeff[2, "t value"],
                                     P = summary(test)$coeff[2, "Pr(>|t|)"]))
}

# CN controls:
for(i in 6:9){ 
  set.seed(100)
  temp <- input %>% select(Diagnosis, Age, Sex, sTREM1, i) %>% filter(Diagnosis %in% "CN")
  test <- lmrob(sTREM1 ~ scale(temp[,5]) + Age + Sex, data = temp, k.max = 2000)
  output <- rbind(output, data.frame(`Transcript variant` = names(temp[c(5)]),
                                     Group = "CN only",
                                     R2 = summary(test)$r.squared,
                                     Estimate = summary(test)$coeff[2, "Estimate"],
                                     SE = summary(test)$coeff[2, "Std. Error"],
                                     `T` = summary(test)$coeff[2, "t value"],
                                     P = summary(test)$coeff[2, "Pr(>|t|)"]))
}

# Multiple testing correction:
output$`FDR-adjusted P` <- p.adjust(output$P, "fdr")

write.xlsx(output, "Fig3de_statistics.xlsx", row.names = F)



# ===================================================================================================================
# v) Association between CSF sTREM1 level and AD diagnosis: ####
# ===================================================================================================================
setwd("~/ADNI/")

CSF_sTREM1 <- read.csv("CruchagaLab_CSF_SOMAscan7k_Protein_matrix_postQC_20230620.csv", h = T) %>% select(RID, VISCODE2, X9266.1) %>% filter(VISCODE2 %in% "bl")
phenotype <- read.table("ADNI_nonhispanic_white_baseline_pheno.txt", h = T)

input <- merge(phenotype, CSF_sTREM1, by = "RID")
input$Amyloid_PET_status <- ifelse(input$AV45 > 1.1, "A+", "A-")
input$DX2 <- paste(input$Amyloid_PET_status, input$DX, sep="")

input_clean <- input %>% select(RID, DX2, AGE, PTGENDER, X9266.1) %>% filter(DX2 %in% c("A-CN","A+Dementia")) %>% na.omit
input_clean$DX2 <- factor(input_clean$DX2, levels = c("A-CN","A+Dementia"))

test <- lmrob(X9266.1 ~ DX2 + AGE + PTGENDER, data = grab, k.max = 2000)
output <- summary(test)$coeff %>% data.frame

write.xlsx(output, "Fig3f_statistics.xlsx")



# ===================================================================================================================
# vi) Association analysis between sTREM1 PGS and microglial phenotypes in postmortem brain sections of AD patients: ####
# ===================================================================================================================
setwd("~/UKBBN/")

input <- read.table("Input_UKBBN_microglial_phenotype_staining.txt", h = T)
output <- NULL

for (i in c(9:14)){ 
  set.seed(100)
  temp <- input %>% select(IID, AGE, SEX, PMD, PC1, PC2, PC3, SCORE1_SUM, i) %>% na.omit
  test <- lmrob(as.numeric(temp[,9]) ~ SCORE1_SUM + AGE + SEX + PMD + PC1 + PC2 + PC3, data = temp, k.max = 2000)
  output <- rbind(output, data.frame(Phenotype = names(temp[c(9)]),
                                     R2 = summary(test)$r.squared,
                                     Estimate = summary(test)$coeff["SCORE1_SUM", "Estimate"],
                                     SE = summary(test)$coeff["SCORE1_SUM", "Std. Error"],
                                     `T` = summary(test)$coeff["SCORE1_SUM", "t value"],
                                     P = summary(test)$coeff["SCORE1_SUM", "Pr(>|t|)"]))
}

# Multiple testing correction:
output$`FDR-adjusted P` <- p.adjust(output$P, "fdr")

write.xlsx(output, "Fig4f_SuppleFig2d-h_statistics.xlsx", row.names = F)
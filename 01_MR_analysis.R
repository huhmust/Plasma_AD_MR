library(MendelianRandomization)
library(tidyverse)
library(ggplot2) 
library(RNOmni)
library(xlsx) 
set.seed(100)

# ===================================================================================================================
# i) Unbiased MR analysis: ####
# ===================================================================================================================
setwd("~/INTERVAL/")

# Load in the summary statistics of instrumental variables:
input <- read.table("Input_AD_risk_MR_analysis.txt", h = T)

# Prepare a list of plasma protein aptamers
exposures <- unique(input$exposure)

output <- NULL
for (i in 1:length(exposures)){
  grab <- input %>% filter(exposure %in% exposures[i])
  
  # Ensure the effect alleles are the same; for flipped effect alleles, multiply -1 to the beta
  grab$betaY_match <- NA
  for (j in 1:nrow(grab)){
    if (grab$Effect_allele_A1_INTERVAL[j] == grab$Effect_allele_Kunkle[j] & grab$Reference_allele_A2_INTERVAL[j] == grab$Non_Effect_allele_Kunkle[j]){ # if match
      grab$betaY_match[j] <- grab$betaY[j]
      
    } else if (grab$Effect_allele_A1_INTERVAL[j] != grab$Effect_allele_Kunkle[j] & grab$Reference_allele_A2_INTERVAL[j] != grab$Non_Effect_allele_Kunkle[j]){ # if mismatch
      grab$betaY_match[j] <- grab$betaY[j]*(-1)
      
    } else {
      print("Final check; Ensure no mismatch between alleles")
    }
  }
  
  # MR analysis
  test <- mr_ivw(mr_input(bx = grab$betaX, 
                          bxse = grab$seX,
                          by = grab$betaY_match, 
                          byse = grab$seY,
                          exposure = grab$exposure[1],
                          outcome = "AD_risk",
                          snps = grab$SNP_hg19))
  
  output <- rbind(output, data.frame(Exposure = test$Exposure,
                                     SNPs = test$SNPs,
                                     F_statistic = test$Fstat,
                                     MR_based_estimate = test$Estimate,
                                     SE = test$StdError,
                                     CIupper = test$CIUpper,
                                     CIlower = test$CILower,
                                     P = test$Pvalue))
}
output$fdr <- p.adjust(output$P, "fdr")

# Save the output
write.xlsx(output, "Fig1a_statistics.xlsx", row.names = F)

# Plot Figure 1a
output_fdr_sig <- output %>% filter(fdr < 0.05)
output_fdr_sig$gene <- str_split_fixed(output_fdr_sig$Exposure, "\\.", 4)[,1]
output_fdr_sig$group <- ifelse(output_fdr_sig$MR_based_estimate > 0, "pos", "neg")
ns <- output %>% filter(fdr > 0.05)
png("Fig1a.png", h = 7.5, w = 17, units = "cm", res = 600)
ggplot(ns, aes(MR_based_estimate, -log10(fdr))) +
  geom_point(col = "grey", size = 1) +
  geom_point(data = output_fdr_sig, aes(x = MR_based_estimate, y = -log10(fdr), fill = group), pch = 21, stroke = 0.2, alpha = .8, size = 2) +
  scale_fill_manual(values = c("dodgerblue1", "firebrick1")) +
  scale_x_continuous(limits = c(-0.62,0.62), breaks = seq(-.6,.6,.1)) +
  scale_y_continuous(limits = c(0,6.5)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.2) +
theme(panel.background = element_blank(), axis.text = element_blank(), axis.title = element_blank(), legend.position = "None")
dev.off()



# ===================================================================================================================
# ii) AD endophenotype MR analysis for candidate proteins: ####
# ===================================================================================================================
setwd("~/ADNI/")

# Prepare a list of candidate plasma proteins
exposures <- unique(output_fdr_sig$Exposure)
input_files <- list.files("AD_endopheno_MR_input_files/")

for (i in 1:6){
  
  input0 <- read.table(paste0("AD_endopheno_MR_input_files/", input_files[i]), h = T)
  output <- NULL
  
  for (j in 1:34){
    
    input <- input0 %>% filter(exposure %in% exposures[j])
    
    # Ensure the effect alleles are the same; for flipped effect alleles, multiply -1 to the beta
    input$betaY_match <- NA
    for (k in 1:nrow(input)){
      if (input$Effect_allele_A1_INTERVAL[k] == input$A1_ADNI[k] & input$Reference_allele_A2_INTERVAL[k] == input$A2_ADNI[k]){ # if match
        input$betaY_match[k] <- input$BETA[k]
        
      } else if (input$Effect_allele_A1_INTERVAL[k] != input$A1_ADNI[k] & input$Reference_allele_A2_INTERVAL[k] != input$A2_ADNI[k]){ # if mismatch
        input$betaY_match[k] <- input$BETA[k]*(-1)
        
      } else {
        print("Final check; Ensure no mismatch between alleles")
      }
    }
    
    test <- mr_ivw(mr_input(bx = input$betaX,
                            bxse = input$seX,
                            by = input$betaY_match,
                            byse = input$SE,
                            exposure = input$exposure[1],
                            outcome = input_files[i],
                            snps = input$SNP_hg19))
    
    output <- rbind(output, data.frame(Exposure = test$Exposure,
                                       Outcome = input_files[i],
                                       SNPs = test$SNPs,
                                       MR_based_estimate = test$Estimate,
                                       SE = test$StdError,
                                       CIupper = test$CIUpper,
                                       CIlower = test$CILower,
                                       P = test$Pvalue))
    
    
  }
  
  output$fdr <- p.adjust(output$P, "fdr")
  
  # Save the output
  write.xlsx(output, paste0(input_files[i], "_output_statistics.xlsx"), row.names = F)
}

# Plot the Figure 1b-g panels:
# Figure 1b
output <- read.xlsx("Input_CSF_Ab42_40_ratio_MR_analysis.txt_output_statistics.xlsx", sheetIndex = 1)
ns <- output %>% filter(fdr > 0.05)
output_fdr_sig <-  output %>% filter(fdr < 0.05)
output_fdr_sig$group <- ifelse(output_fdr_sig$MR_based_estimate > 0, "pos", "neg")
png("AD_endophenotype_MR_CSF_Ab42_40_ratio.png",  h = 4.3*1.5, w = 4.7*1.5, units = "cm", res = 600)
ggplot(ns, aes(MR_based_estimate, -log10(fdr))) +
  geom_point(col = "grey", size = 1) +
  geom_point(data = output_fdr_sig, aes(x = MR_based_estimate, y = -log10(fdr), fill = group), pch = 21, stroke = 0.2, alpha = .8,size = 2) +
  scale_fill_manual(values = c("dodgerblue1","firebrick1")) +
  scale_x_continuous(limits = c(-1.1,1.1)) +
  scale_y_continuous(limits = c(0,4), breaks = c(0,2,4)) + 
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.2) +
  theme(panel.background = element_blank(), axis.text = element_blank(), axis.title = element_blank(), legend.position = "None")
dev.off()

# Figure 1c
output <- read.xlsx("Input_CSF_pTau181_MR_analysis.txt_output_statistics.xlsx", sheetIndex = 1)
ns <- output %>% filter(fdr > 0.05)
output_fdr_sig <-  output %>% filter(fdr < 0.05)
output_fdr_sig$group <- ifelse(output_fdr_sig$MR_based_estimate > 0, "pos", "neg")
png("AD_endophenotype_MR_CSF_pTau181.png",  h = 4.3*1.5, w = 4.7*1.5, units = "cm", res = 600)
ggplot(ns, aes(MR_based_estimate, -log10(fdr))) +
  geom_point(col = "grey", size = 1) +
  geom_point(data = output_fdr_sig, aes(x = MR_based_estimate, y = -log10(fdr), fill = group), pch = 21, stroke = 0.2, alpha = .8,size = 2) +
  scale_fill_manual(values = c("firebrick1")) +
  scale_x_continuous(limits = c(-.5,.5)) +
  scale_y_continuous(limits = c(0,4), breaks = c(0,2,4)) + 
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.2) +
  theme(panel.background = element_blank(), axis.text = element_blank(), axis.title = element_blank(), legend.position = "None")
dev.off()

# Figure 1d
output <- read.xlsx("Input_CSF_NFL_MR_analysis.txt_output_statistics.xlsx", sheetIndex = 1)
ns <- output %>% filter(fdr > 0.05)
output_fdr_sig <-  output %>% filter(fdr < 0.05)
output_fdr_sig$group <- ifelse(output_fdr_sig$MR_based_estimate > 0, "pos", "neg")
png("AD_endophenotype_MR_CSF_NFL.png",  h = 4.3*1.5, w = 4.7*1.5, units = "cm", res = 600)
ggplot(ns, aes(MR_based_estimate, -log10(fdr))) +
  geom_point(col = "grey", size = 1) +
  geom_point(data = output_fdr_sig, aes(x = MR_based_estimate, y = -log10(fdr), fill = group), pch = 21, stroke = 0.2, alpha = .8,size = 2) +
  scale_fill_manual(values = c("firebrick1")) +
  scale_x_continuous(limits = c(-1.1,1.1)) +
  scale_y_continuous(limits = c(0,4), breaks = c(0,2,4)) + 
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.2) +
  theme(panel.background = element_blank(), axis.text = element_blank(), axis.title = element_blank(), legend.position = "None")
dev.off()

# Figure 1e
output <- read.xlsx("Input_CSF_total_Tau_MR_analysis.txt_output_statistics.xlsx", sheetIndex = 1)
ns <- output %>% filter(fdr > 0.05)
output_fdr_sig <-  output %>% filter(fdr < 0.05)
output_fdr_sig$group <- ifelse(output_fdr_sig$MR_based_estimate > 0, "pos", "neg")
png("AD_endophenotype_MR_CSF_total_Tau.png",  h = 4.3*1.5, w = 4.7*1.5, units = "cm", res = 600)
ggplot(ns, aes(MR_based_estimate, -log10(fdr))) +
  geom_point(col = "grey", size = 1) +
  geom_point(data = output_fdr_sig, aes(x = MR_based_estimate, y = -log10(fdr), fill = group), pch = 21, stroke = 0.2, alpha = .8,size = 2) +
  scale_fill_manual(values = c("dodgerblue1","firebrick1")) +
  scale_x_continuous(limits = c(-.5,.5)) +
  scale_y_continuous(limits = c(0,4), breaks = c(0,2,4)) + 
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.2) +
  theme(panel.background = element_blank(), axis.text = element_blank(), axis.title = element_blank(), legend.position = "None")
dev.off()

# Figure 1f
output <- read.xlsx("Input_CSF_GAP43_MR_analysis.txt_output_statistics.xlsx", sheetIndex = 1)
ns <- output %>% filter(fdr > 0.05)
output_fdr_sig <-  output %>% filter(fdr < 0.05)
output_fdr_sig$group <- ifelse(output_fdr_sig$MR_based_estimate > 0, "pos", "neg")
png("AD_endophenotype_MR_CSF_GAP43.png",  h = 4.3*1.5, w = 4.7*1.5, units = "cm", res = 600)
ggplot(ns, aes(MR_based_estimate, -log10(fdr))) +
  geom_point(col = "grey", size = 1) +
  geom_point(data = output_fdr_sig, aes(x = MR_based_estimate, y = -log10(fdr), fill = group), pch = 21, stroke = 0.2, alpha = .8,size = 2) +
  scale_fill_manual(values = c("dodgerblue1","firebrick1")) +
  scale_x_continuous(limits = c(-.5,.5)) +
  scale_y_continuous(limits = c(0,4), breaks = c(0,2,4)) + 
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.2) +
  theme(panel.background = element_blank(), axis.text = element_blank(), axis.title = element_blank(), legend.position = "None")
dev.off()

# Figure 1g
output <- read.xlsx("Input_CSF_NG_MR_analysis.txt_output_statistics.xlsx", sheetIndex = 1)
ns <- output %>% filter(fdr > 0.05)
output_fdr_sig <-  output %>% filter(fdr < 0.05)
output_fdr_sig$group <- ifelse(output_fdr_sig$MR_based_estimate > 0, "pos", "neg")
png("AD_endophenotype_MR_CSF_NG.png",  h = 4.3*1.5, w = 4.7*1.5, units = "cm", res = 600)
ggplot(ns, aes(MR_based_estimate, -log10(fdr))) +
  geom_point(col = "grey", size = 1) +
  geom_point(data = output_fdr_sig, aes(x = MR_based_estimate, y = -log10(fdr), fill = group), pch = 21, stroke = 0.2, alpha = .8,size = 2) +
  scale_fill_manual(values = c("dodgerblue1","firebrick1")) +
  scale_x_continuous(limits = c(-1.1,1.1)) +
  scale_y_continuous(limits = c(0,4), breaks = c(0,2,4)) + 
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.2) +
  theme(panel.background = element_blank(), axis.text = element_blank(), axis.title = element_blank(), legend.position = "None")
dev.off()



# ===================================================================================================================
# iii) Mediation MR analysis (multivariate MR): ####
# ===================================================================================================================
setwd("~/ADNI/")

CSF_sTREM1 <- read.csv("CruchagaLab_CSF_SOMAscan7k_Protein_matrix_postQC_20230620.csv", h = T) %>% select(RID, VISCODE2, X9266.1) %>% filter(VISCODE2 %in% "bl")
phenotype <- read.table("ADNI_nonhispanic_white_baseline_pheno.txt", h = T) %>% select(PTID, RID, PTGENDER, AGE, DX)
genotype <- read.table("ADNI_plasma_sTREM1_instrumental_variables_13_pQTLs_genotype_PCs.txt", h = T)
IV_metadata <- read.table("ADNI_13_IVs_metadata.txt", h = T)

input0 <- merge(phenotype, genotype, by = "PTID")
input <- merge(input0, CSF_sTREM1, by = "RID") %>% na.omit

test <- lm(log(X9266.1) ~ AGE + PTGENDER + PC1 + PC2 + PC3 + DX, data = input) 
input$norm_csf_strem1 <- RankNorm(summary(test)$residuals)

mediator <- NULL
for (i in 6:18){
  test <- lm(norm_csf_strem1 ~ input[,i], data = input)
  mediator <- rbind(mediator, data.frame(SNP_ADNI = names(input[c(i)]),
                                         betaM = summary(test)$coeff[2,1],
                                         seM = summary(test)$coeff[2,2]))
}

mediator$SNP_ADNI <- gsub("\\.",":",mediator$SNP_ADNI)
mediator_meta <- merge(mediator, IV_metadata, by = "SNP_ADNI")

mediator_meta$betaM_match <- NULL
for (j in 1:nrow(mediator_meta)){
  if (mediator_meta$Effect_allele_INTERVAL[j] == mediator_meta$A1_ADNI_effect[j] & mediator_meta$Ref_allele_INTERVAL[j] == mediator_meta$A2_ADNI_reference[j]){ # if match
    mediator_meta$betaM_match[j] <- mediator_meta$betaM[j]
    
  } else if (mediator_meta$Effect_allele_INTERVAL[j] != mediator_meta$A1_ADNI_effect[j] & mediator_meta$Ref_allele_INTERVAL[j] != mediator_meta$A2_ADNI_reference[j]){ # if mismatch
    mediator_meta$betaM_match[j] <- mediator_meta$betaM[j]*(-1)
    
  } else {
    print("Final check; Ensure no mismatch between alleles")
    
  }
}

Plasma_sTREM1_AD_MR_input <- read.table("~/INTERVAL/Input_AD_risk_MR_analysis.txt", h = T) %>% filter(exposure %in% "TREM1.9266.1.3")

Plasma_sTREM1_AD_MR_input$betaY_match <- NA

for (j in 1:nrow(Plasma_sTREM1_AD_MR_input)){
  if (Plasma_sTREM1_AD_MR_input$Effect_allele_A1_INTERVAL[j] == Plasma_sTREM1_AD_MR_input$Effect_allele_Kunkle[j] & Plasma_sTREM1_AD_MR_input$Reference_allele_A2_INTERVAL[j] == Plasma_sTREM1_AD_MR_input$Non_Effect_allele_Kunkle[j]){ # if match
    Plasma_sTREM1_AD_MR_input$betaY_match[j] <- Plasma_sTREM1_AD_MR_input$betaY[j]
    
  } else if (Plasma_sTREM1_AD_MR_input$Effect_allele_A1_INTERVAL[j] != Plasma_sTREM1_AD_MR_input$Effect_allele_Kunkle[j] & Plasma_sTREM1_AD_MR_input$Reference_allele_A2_INTERVAL[j] != Plasma_sTREM1_AD_MR_input$Non_Effect_allele_Kunkle[j]){ # if mismatch
    Plasma_sTREM1_AD_MR_input$betaY_match[j] <- Plasma_sTREM1_AD_MR_input$betaY[j]*(-1)
    
  } else {
    print("Final check; Ensure no mismatch between alleles")
    
  }
}

mediation_analysis_input <- merge(Plasma_sTREM1_AD_MR_input, mediator_meta, by.x = "SNP_hg19", by.y = "SNP_INTERVAL")

test <- mr_mvivw(mr_mvinput(bx = cbind(mediation_analysis_input$betaX, mediation_analysis_input$betaM_match), 
                            bxse = cbind(mediation_analysis_input$seX, mediation_analysis_input$seM),
                            by = mediation_analysis_input$betaY_match, 
                            byse = mediation_analysis_input$seY, 
                            exposure = c("Plasma_sTREM1","CSF_sTREM1"), 
                            outcome = "AD_risk"))
test %>% print
test$Estimate %>% print
test$Pvalue %>% print



# ===================================================================================================================
# iv) Mediation MR analysis (two-step MR): ####
# ===================================================================================================================
setwd("~/ADNI/")

CSF_sTREM1 <- read.csv("CruchagaLab_CSF_SOMAscan7k_Protein_matrix_postQC_20230620.csv", h = T) %>% select(RID, VISCODE2, X9266.1) %>% filter(VISCODE2 %in% "bl")
phenotype <- read.table("ADNI_nonhispanic_white_baseline_pheno.txt", h = T) %>% select(PTID, RID, PTGENDER, AGE, DX)

genotype_csf <- read.table("ADNI_CSF_sTREM1_instrumental_variables_2_pQTLs_genotype_PCs.txt", h = T)
IV_metadata_csf <- read.table("ADNI_2_IVs_metadata.txt", h = T)

input0 <- merge(phenotype, genotype_csf, by = "PTID")
input <- merge(input0, CSF_sTREM1, by = "RID") %>% na.omit

test <- lm(log(X9266.1) ~ AGE + PTGENDER + PC1 + PC2 + PC3 + DX, data = input) 
input$norm_csf_strem1 <- RankNorm(summary(test)$residuals)

mediator <- NULL
for (i in 6:7){
  test <- lm(norm_csf_strem1 ~ input[,i], data = input)
  mediator <- rbind(mediator, data.frame(SNP_ADNI = names(input[c(i)]),
                                         betaM = summary(test)$coeff[2,1],
                                         seM = summary(test)$coeff[2,2]))
}

mediator$SNP_hg38 <- gsub("\\.",":",mediator$SNP_ADNI)
mediator_meta <- merge(mediator, IV_metadata_csf, by = "SNP_hg38")

input <- read.table("Kunkle_summary_statistics_CSF_sTREM1_pQTLs.txt", h = T)

m_y <- merge(mediator_meta, input, by.x = "SNP_hg19", by.y = "SNP")

test <- mr_ivw(mr_input(bx = m_y$betaM, 
                        bxse = m_y$seM, 
                        by = m_y$Beta, 
                        m_y$SE,
                        exposure = "CSF_sTREM1",
                        outcome = "AD_risk",
                        snps = m_y$SNP_hg19))

output <- NULL
output <- rbind(output, data.frame(Type = "M_Y",
                                   SNPs = test$SNPs,
                                   MR_based_estimate = test$Estimate,
                                   SE = test$StdError,
                                   CIupper = test$CIUpper,
                                   CIlower = test$CILower,
                                   P = test$Pvalue))

genotype_plasma <- read.table("ADNI_plasma_sTREM1_instrumental_variables_13_pQTLs_genotype_PCs.txt", h = T)
IV_metadata_plasma <- read.table("ADNI_13_IVs_metadata.txt", h = T)

input0 <- merge(phenotype, genotype_plasma, by = "PTID")
input <- merge(input0, CSF_sTREM1, by = "RID") %>% na.omit

test <- lm(log(X9266.1) ~ AGE + PTGENDER + PC1 + PC2 + PC3 + DX, data = input) 
input$norm_csf_strem1 <- RankNorm(summary(test)$residuals)

mediator <- NULL
for (i in 6:18){
  test <- lm(norm_csf_strem1 ~ input[,i], data = input)
  mediator <- rbind(mediator, data.frame(SNP_ADNI = names(input[c(i)]),
                                         betaM = summary(test)$coeff[2,1],
                                         seM = summary(test)$coeff[2,2]))
}

mediator$SNP_ADNI <- gsub("\\.",":",mediator$SNP_ADNI)
mediator_meta <- merge(mediator, IV_metadata_plasma, by = "SNP_ADNI")

mediator_meta$betaM_match <- NULL
for (j in 1:nrow(mediator_meta)){
  if (mediator_meta$Effect_allele_INTERVAL[j] == mediator_meta$A1_ADNI_effect[j] & mediator_meta$Ref_allele_INTERVAL[j] == mediator_meta$A2_ADNI_reference[j]){ # if match
    mediator_meta$betaM_match[j] <- mediator_meta$betaM[j]
    
  } else if (mediator_meta$Effect_allele_INTERVAL[j] != mediator_meta$A1_ADNI_effect[j] & mediator_meta$Ref_allele_INTERVAL[j] != mediator_meta$A2_ADNI_reference[j]){ # if mismatch
    mediator_meta$betaM_match[j] <- mediator_meta$betaM[j]*(-1)
    
  } else {
    print("Final check; Ensure no mismatch between alleles")
    
  }
}

Plasma_sTREM1_AD_MR_input <- read.table("~/INTERVAL/Input_AD_risk_MR_analysis.txt", h = T) %>% filter(exposure %in% "TREM1.9266.1.3")

Plasma_sTREM1_AD_MR_input$betaY_match <- NA

for (j in 1:nrow(Plasma_sTREM1_AD_MR_input)){
  if (Plasma_sTREM1_AD_MR_input$Effect_allele_A1_INTERVAL[j] == Plasma_sTREM1_AD_MR_input$Effect_allele_Kunkle[j] & Plasma_sTREM1_AD_MR_input$Reference_allele_A2_INTERVAL[j] == Plasma_sTREM1_AD_MR_input$Non_Effect_allele_Kunkle[j]){ # if match
    Plasma_sTREM1_AD_MR_input$betaY_match[j] <- Plasma_sTREM1_AD_MR_input$betaY[j]
    
  } else if (Plasma_sTREM1_AD_MR_input$Effect_allele_A1_INTERVAL[j] != Plasma_sTREM1_AD_MR_input$Effect_allele_Kunkle[j] & Plasma_sTREM1_AD_MR_input$Reference_allele_A2_INTERVAL[j] != Plasma_sTREM1_AD_MR_input$Non_Effect_allele_Kunkle[j]){ # if mismatch
    Plasma_sTREM1_AD_MR_input$betaY_match[j] <- Plasma_sTREM1_AD_MR_input$betaY[j]*(-1)
    
  } else {
    print("Final check; Ensure no mismatch between alleles")
    
  }
}

x_m <- merge(Plasma_sTREM1_AD_MR_input, mediator_meta, by.x = "SNP_hg19", by.y = "SNP_INTERVAL")
x_m <- x_m %>% filter(!rsID %in% "rs12526284")

test <- mr_ivw(mr_input(bx = x_m$betaX, 
                        bxse = x_m$seX, 
                        by = x_m$betaM_match,
                        byse = x_m$seM,
                        exposure = "plasma_sTREM1",
                        outcome = "CSF_sTREM1",
                        snps = x_m$SNP_hg19))

output <- rbind(output, data.frame(Type = "X_M",
                                   SNPs = test$SNPs,
                                   MR_based_estimate = test$Estimate,
                                   SE = test$StdError,
                                   CIupper = test$CIUpper,
                                   CIlower = test$CILower,
                                   P = test$Pvalue))

test <- mr_ivw(mr_input(bx = x_m$betaX, 
                        bxse = x_m$seX, 
                        by = x_m$betaY_match, 
                        byse = x_m$seY,
                        exposure = "plasma_sTREM1",
                        outcome = "AD_risk",
                        snps = x_m$SNP_hg19))

output <- rbind(output, data.frame(Type = "X_Y",
                                   SNPs = test$SNPs,
                                   MR_based_estimate = test$Estimate,
                                   SE = test$StdError,
                                   CIupper = test$CIUpper,
                                   CIlower = test$CILower,
                                   P = test$Pvalue))

beta_x_m <- output[output$Type%in%"X_M",3] 
se_x_m <- output[output$Type%in%"X_M",4] 

beta_m_y <- output[output$Type%in%"M_Y",3] 
se_m_y <- output[output$Type%in%"M_Y",4] 

beta_indirect <- beta_x_m * beta_m_y
var_indirect <- (beta_m_y^2 * se_x_m^2) + (beta_x_m^2 * se_m_y^2)
se_indirect <- sqrt(var_indirect)

z <- beta_indirect / se_indirect
p_indirect <- 2 * (1 - pnorm(abs(z)))

beta_indirect %>% print
se_indirect %>% print
p_indirect %>% print



# ===================================================================================================================
# v) Cerebrovascular function MR: ####
# ===================================================================================================================
setwd("~/ADNI/")

input_files <- list.files("Cerebrovascular_function_MR_input/")

output <- NULL
for (i in c(1:length(input_files))){ 
  input <- read.table(paste0("Cerebrovascular_function_MR_input/",input_files[i]), h = T)
  
  input$betaY_match <- NA
  
  for (k in 1:nrow(input)){
    if (input$Effect_allele_A1_INTERVAL[k] == input$A1_ADNI[k] & input$Reference_allele_A2_INTERVAL[k] == input$A2_ADNI[k]){ # if match
      input$betaY_match[k] <- input$BETA[k]
      
    } else if (input$Effect_allele_A1_INTERVAL[k] != input$A1_ADNI[k] & input$Reference_allele_A2_INTERVAL[k] != input$A2_ADNI[k]){ # if mismatch
      input$betaY_match[k] <- input$BETA[k]*(-1)
      
    } else {
      print("Final check; Ensure no mismatch between alleles")
      
    }
  }
  
  test <- mr_ivw(mr_input(bx = input$betaX, 
                          bxse = input$seX, 
                          by = input$betaY_match, 
                          byse = input$SE,
                          exposure = "Plasma_sTREM1",
                          outcome = input_files[i],
                          snps = input$SNP_hg19))
  
  output <- rbind(output, data.frame(Exposure = "Plasma_sTREM1",
                                     Outcome = input_files[i],
                                     SNPs = test$SNPs,
                                     MR_based_estimate = test$Estimate,
                                     SE = test$StdError,
                                     CIupper = test$CIUpper,
                                     CIlower = test$CILower,
                                     P = test$Pvalue))
}

library(readr)
library(DESeq2)
library(data.table)
library(biomaRt)
library(dplyr)

# RNAseq expression raw count data
countdata<-read_tsv("~/RNAseq/RSEM_isoform_count.raw.txt")

# Phenotype data
sample_info <-read_tsv("~/RNAseq/20251203_final_RNAseq_pheno_baseline.txt")

# Match samples in RNAseq data with phenotype data
IDs_to_keep <- sample_info$RNA_id
sample_filtered_countdata <- countdata[, IDs_to_keep]
sample_filtered_countdata<- cbind(countdata[c(1,2)],sample_filtered_countdata)
isoform_gene_map <- sample_filtered_countdata[, c( "Gene","Isoform")]
count_matrix <- sample_filtered_countdata[, -(1:2)]
rownames(count_matrix) <- sample_filtered_countdata$Isoform

#filter low expression genes
#only keep genes that have count >=6 in 20% of samples
num_samples <- ncol(count_matrix) #=1603 samples
genes_to_keep <- rowSums(count_matrix >= 6) >= 0.2 * num_samples
genes_to_keep <- which(genes_to_keep) # Get the indices of rows that meet the condition
gene_filtered_countdata <- count_matrix[genes_to_keep, ] #81864 genes

#convert countdata to a matrix for DESeq2 input
#DESeq2 requires an integer count matrix, so need to round up the raw count first. 
final_filtered_countdata<-as.matrix(gene_filtered_countdata)
final_filtered_countdata <- round(final_filtered_countdata)

#make sure samples are identical in ID and order in expression and phenotype table
identical(colnames(final_filtered_countdata),sample_info$RNA_id) #TRUE

#scale age
sample_info$scaled_age <- scale(sample_info$age, center = TRUE, scale = TRUE) %>% as.numeric()

#create DESeqDataSet object dds for DEG analysis
dds <- DESeqDataSetFromMatrix(countData = final_filtered_countdata,
                              colData = sample_info,
                              design = ~ sex + scaled_age + pheno_code)

dds <-DESeq(dds)

#extract results of the anlaysis that compares expression level between group1 and 2
#the second element in the level is "1" and it is used as baseline in the comparison, so the direction of FC is correct.
results1 <- results(dds, name = "pheno_code", alpha = 0.05)
deg_results <- as.data.frame(results1)

#add gene and isoform name
deg_results$gene <- isoform_gene_map$Gene[match(rownames(deg_results), isoform_gene_map$Isoform)]
deg_results$isoform <- rownames(deg_results)

fwrite(as.data.frame(deg_results), "~/RNAseq/isoform_DEG_results_raw.csv", row.names=F, quote=F)

# Output expression level:

library(readr)
library(dplyr)
library(ggplot2)
library(corrplot)
library(gridExtra)
library(tximport)
library(edgeR)
library(RNOmni)

txi_rsem_isoform <- readRDS("~/RNAseq/RSEM_isoform_tximport.rds")
clean_samples <- read.table("~/RNAseq/Clean_analysis_samples.txt")

Clean_analysis_samples.txt
keep_isoform_tpm_idx <- txi_rsem_isoform$abundance[, clean_samples$V1] %>% 
  apply(., 1, function(x) (sum(x > 0.1) / length(x)) > 0.2)
keep_isoform_count_idx <- txi_rsem_isoform$counts[, clean_samples$V1] %>% 
  apply(., 1, function(x) (sum(x >= 6) / length(x)) > 0.2)
keep_isoform_idx <- keep_isoform_tpm_idx & keep_isoform_count_idx

rsem_isoform_tmm <- norm_cpm(txi_rsem_isoform, keep_isoform_idx, clean_samples$V1)

TREM1_isoform <- c("ENST00000589614","ENST00000244709","ENST00000334475","ENST00000591620")
rsem_isoform_tmm_TREM1 <- rsem_isoform_tmm[TREM1_isoform,sample_info$RNA_id]

write_tsv(rsem_isoform_tmm_TREM1, "~/RNAseq/final_filtered_TMM_exclude_new_hospital_TREM1_isoform.txt")

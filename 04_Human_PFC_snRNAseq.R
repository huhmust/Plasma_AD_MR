# ===================================================================================================================
# i) Pre-processing ####
# ===================================================================================================================
library(patchwork)
library(ggplot2)
library(Seurat)
library(SoupX)
library(dplyr)
set.seed(100)
setwd("~/UKBBN_snRNAseq")

# Load in phenotype of UKBBN samples with both snRNAseq and WGS
phenotype <- read.table("Phenotype/Input_phenotype.txt", h = T)

# Prepare list of lnc RNA and pseudogenes to exclude
remove_genes <- read.table("Homo_sapiens.GRCh38.101.lnc_pseudo.gtf.gz.list", h = F)[,1] 

seu_list <- list()

for (i in 1:nrow(phenotype)){
  # Load data and estimate soup profile
  sc <- load10X(paste0("out/UKBBN_frontal_cortex_snRNAseq_OUTPUT/Output_", phenotype$IID[i], "/outs"))
  
  # Estimate rho
  sc <- autoEstCont(sc)
  
  # Clean the data
  counts <- adjustCounts(sc, roundToInt = TRUE)
  
  # Filter cells with unique feature counts less than 200 and more than 5000, and over 5% mitochondrial counts
  seu <- CreateSeuratObject(counts, min.cells = 10)
  seu$percent.mt <- PercentageFeatureSet(seu, pattern = "^MT-")
  seu <- subset(seu, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 5) # nolint
  
  # Remove lnc & pseudogenes after filtering cells by gene number
  counts <- GetAssayData(seu, slot = "counts", assay = "RNA")
  counts <- counts[!rownames(counts) %in% remove_genes, ] 
  seu <- CreateSeuratObject(counts, project = phenotype$IID[i])
  seu <- RenameCells(object = seu, add.cell.id = phenotype$IID[i])
  
  # Add meta data
  seu$Diagnosis <- toString(phenotype$Diagnosis[i])
  seu$Sex <- toString(phenotype$Sex[i])
  seu$Age <- toString(phenotype$Age[i])
  seu$PMD <- toString(phenotype$PMD[i])
  
  seu_list[[i]] <- seu
}

# Fast integration using reciprocal PCA:
seu_list <- lapply(X = seu_list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x)
})

features <- SelectIntegrationFeatures(object.list = seu_list)
seu_list <- lapply(X = seu_list, FUN = function(x) {
  x <- ScaleData(x, features = features)
  x <- RunPCA(x, features = features)
})

anchors <- FindIntegrationAnchors(object.list = seu_list, reduction = "rpca", dims = 1:50, reference = c(1,2,3,4))
seu <- IntegrateData(anchorset = anchors, dims = 1:50)

DefaultAssay(seu) <- "integrated"

seu <- ScaleData(seu)
seu <- RunPCA(seu)

png("Plots/elbowplot.png", h = 15, w = 10, units = "cm", res = 600)
ElbowPlot(seu, ndims = 50)
dev.off()

# Select dimensions based on elbow plot
seu <- RunUMAP(seu, dims = 1:50)
seu <- FindNeighbors(seu, reduction = "pca", dims = 1:50)
seu <- FindClusters(seu, resolution = 0.1)

DefaultAssay(seu) <- "RNA"

png("Plots/UMAP_res_.1.png", h = 20, w = 20, res = 300, units = "cm")
DimPlot(seu, reduction = "umap", label = T, raster = T)
dev.off()

png("Plots/Dotplot_res_.1.png", h = 20, w = 20, res = 300, units = "cm")
DotPlot(seu, features = c(
  "SYT1", "SNAP25", # Neurons
  "PLP1", "MOBP", # Oligo
  "SLC1A2", "AQP4", # Astro
  "VCAN", "CSPG4", # OPC
  "DOCK8", "C3", # Mic
  "CLDN5", "FLT1", # Endo
  "PDGFRB")) + # Peri
  coord_fixed(ratio = 1) +
  theme(axis.text.x = element_text(angle = 90))
dev.off()

seu <- RenameIdents(seu, 
                    `1`= "Neuro",`4`= "Neuro",`7`= "Neuro",`9`= "Neuro",`10`= "Neuro",`13`= "Neuro",`16`= "Neuro",`17`= "Neuro",
                    `5`= "Neuro",`6`= "Neuro",`11`= "Neuro",
                    `2`= "Astro",
                    `8` = "Micro",
                    `0` = "Oligo",
                    `3` = "OPC",
                    `14` = "BVC",
                    `12` = "multiple_celltype_markers",`15` = "multiple_celltype_markers",`18` = "multiple_celltype_markers"
)

seu <- subset(seu, idents = c("Neuro","Astro","Micro","Oligo","OPC","BVC"))
seu [['integrated']] <- NULL

celltypes <- c("Neuro","Astro","Micro","Oligo","OPC","BVC")
for (i in 1:6){
  sub <- subset(seu, idents = celltypes[i])
  assign(celltypes[i], sub)
}

# Manually filter cells expressing other celltype markers
png("Plots/Annotated_Micro_Featureplot.png", h = 50, w = 50, res = 300, units = "cm")
FeaturePlot(Micro, features = c(
  "SYT1", "SNAP25", "MAP1A", "MAP1B", "MAP2", "SYT1", "THY1", "NRGN", "GRIN1", "SLC17A7", "CAMK2A", "GAD1", "GAD2", # Neurons
  "PLP1", "MOBP", # Oligo
  "SLC1A2", "AQP4", "GFAP", # Astro
  "VCAN", "CSPG4", # OPC
  "DOCK8", "C3", # Mic
  "CLDN5", "FLT1","PDGFRB" # BVC
  ), order = T, keep.scale = "all")
dev.off()

Micro_filtered <- subset(Micro, subset = MOG == 0 & PLP1 < 2 & CLDN5 == 0)

png("Plots/Annotated_Micro_Featureplot_filtered.png", h = 50, w = 50, res = 300, units = "cm")
FeaturePlot(Micro_filtered, features = c(
  "SYT1", "SNAP25", "MAP1A", "MAP1B", "MAP2", "SYT1", "THY1", "NRGN", "GRIN1", "SLC17A7", "CAMK2A", "GAD1", "GAD2", # Neurons
  "PLP1", "MOBP", # Oligo
  "SLC1A2", "AQP4", "GFAP", # Astro
  "VCAN", "CSPG4", # OPC
  "DOCK8", "C3", # Mic
  "CLDN5", "FLT1", "PDGFRB" # BVC
  ), order = T, keep.scale = "all")
dev.off()

png("Plots/Annotated_BVC_Featureplot.png", h = 50, w = 50, res = 300, units = "cm")
FeaturePlot(BVC, features = c(
  "SYT1", "SNAP25", "MAP1A", "MAP1B", "MAP2", "SYT1", "THY1", "NRGN", "GRIN1", "SLC17A7", "CAMK2A", "GAD1", "GAD2", # Neurons
  "PLP1", "MOBP", # Oligo
  "SLC1A2", "AQP4", "GFAP", # Astro
  "VCAN", "CSPG4", # OPC
  "DOCK8", "C3", # Mic
  "CLDN5", "FLT1","PDGFRB" # BVC
  ), order = T, keep.scale = "all")
dev.off()

BVC_filtered <- subset(BVC, subset = SLC1A2 == 0 & C3 < 2)

png("Plots/Annotated_BVC_Featureplot_filtered.png", h = 50, w = 50, res = 300, units = "cm")
FeaturePlot(BVC_filtered, features = c(
  "SYT1", "SNAP25", "MAP1A", "MAP1B", "MAP2", "SYT1", "THY1", "NRGN", "GRIN1", "SLC17A7", "CAMK2A", "GAD1", "GAD2", # Neurons
  "PLP1", "MOBP", # Oligo
  "SLC1A2", "AQP4", "GFAP", # Astro
  "VCAN", "CSPG4", # OPC
  "DOCK8", "C3", # Mic
  "CLDN5", "FLT1","PDGFRB" # BVC
), order = T, keep.scale = "all")
dev.off()

png("Plots/Annotated_Oligo_Featureplot.png", h = 50, w = 50, res = 300, units = "cm")
FeaturePlot(Oligo, features = c(
  "SYT1", "SNAP25", "MAP1A", "MAP1B", "MAP2", "SYT1", "THY1", "NRGN", "GRIN1", "SLC17A7", "CAMK2A", "GAD1", "GAD2", # Neurons
  "PLP1", "MOBP", # Oligo
  "SLC1A2", "AQP4", "GFAP", # Astro
  "VCAN", "CSPG4", # OPC
  "DOCK8", "C3", # Mic
  "CLDN5", "FLT1","PDGFRB" # BVC
), order = T, keep.scale = "all")
dev.off()

Oligo_filtered <- subset(Oligo, subset = SLC17A7 < 2 & CAMK2A < 2 & SNAP25 < 2)

png("Plots/Annotated_Oligo_Featureplot_filtered.png", h = 50, w = 50, res = 300, units = "cm")
FeaturePlot(Oligo_filtered, features = c(
  "SYT1", "SNAP25", "MAP1A", "MAP1B", "MAP2", "SYT1", "THY1", "NRGN", "GRIN1", "SLC17A7", "CAMK2A", "GAD1", "GAD2", # Neurons
  "PLP1", "MOBP", # Oligo
  "SLC1A2", "AQP4", "GFAP", # Astro
  "VCAN", "CSPG4", # OPC
  "DOCK8", "C3", # Mic
  "CLDN5", "FLT1","PDGFRB" # BVC
), order = T, keep.scale = "all")
dev.off()

seu2 <- merge(x = Neuro, y = list(Astro, Micro_filtered, Oligo_filtered, OPC, BVC_filtered))

saveRDS(seu2, "Manually_filtered.RDS")



# ===================================================================================================================
# ii) DoubletFinder ####
# Note: Adapted from https://rpubs.com/kenneditodd/doublet_finder_example 
# ===================================================================================================================
library(dplyr)
library(patchwork)
library(ggplot2)
library(DoubletFinder)
library(Seurat)
library(Matrix)
library(fields)
library(KernSmooth)
library(ROCR)
library(parallel)
set.seed(100)
setwd("~/UKBBN_snRNAseq")

seu <- readRDS("Manually_filtered.RDS")

# DoubletFinder
seu_split <- SplitObject(seu, split.by = "orig.ident")
rm("seu")

for (i in 1:length(seu_split)) {
  temp <- seu_split[[i]]
  temp <- temp %>% NormalizeData() %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
  
  # Find significant PCs
  stdv <- temp[["pca"]]@stdev
  sum.stdv <- sum(temp[["pca"]]@stdev)
  percent.stdv <- (stdv / sum.stdv) * 100
  cumulative <- cumsum(percent.stdv)
  co1 <- which(cumulative > 90 & percent.stdv < 5)[1]
  co2 <- sort(which((percent.stdv[1:length(percent.stdv) - 1] - 
                       percent.stdv[2:length(percent.stdv)]) > 0.1), 
              decreasing = T)[1] + 1
  min.pc <- min(co1, co2)
  print(min.pc)
  
  # pK identification (no ground-truth)
  sweep.list <- paramSweep_v3(temp, PCs = 1:min.pc)
  sweep.stats <- summarizeSweep(sweep.list)
  bcmvn <- find.pK(sweep.stats)
  
  # Optimal pK is the max of the bimodality coefficent (BCmvn) distribution
  bcmvn.max <- bcmvn[which.max(bcmvn$BCmetric),]
  optimal.pk <- bcmvn.max$pK
  optimal.pk <- as.numeric(levels(optimal.pk))[optimal.pk]
  
  # Homotypic doublet proportion estimate
  annotations <- temp@active.ident
  homotypic.prop <- modelHomotypic(annotations) 
  nExp.poi <- round(optimal.pk * nrow(temp@meta.data)) 
  nExp.poi.adj <- round(nExp.poi * (1 - homotypic.prop))
  
  # run DoubletFinder
  temp <- doubletFinder_v3(seu = temp, 
                           PCs = 1:min.pc, 
                           pK = optimal.pk,
                           nExp = nExp.poi.adj)
  metadata <- temp@meta.data
  colnames(metadata)[ncol(metadata)] <- "doublet_finder"
  temp@meta.data <- metadata
  
  # Remove doublets
  temp2 <- subset(temp, doublet_finder == "Singlet")
  seu_split[[i]] <- temp2
  remove(temp2)
}

seu_split <- lapply(X = seu_split, FUN = function(x) {
  x <- NormalizeData(x, verbose = T)
  x <- FindVariableFeatures(x, verbose = T)
})

features <- SelectIntegrationFeatures(object.list = seu_split)
seu_split <- lapply(X = seu_split, FUN = function(x) {
  x <- ScaleData(x, features = features, verbose = T)
  x <- RunPCA(x, features = features, verbose = T)
})

anchors <- FindIntegrationAnchors(object.list = seu_split, reduction = "rpca", dims = 1:50, reference = c(1,2,3,4))
seu <- IntegrateData(anchorset = anchors, dims = 1:50)

DefaultAssay(seu) <- "integrated"

seu <- ScaleData(seu, verbose = T)
seu <- RunPCA(seu, verbose = T)

png("Plots/Singlet_elbowplot.png", h = 10, w = 10, units = "cm", res = 600)
ElbowPlot(seu, ndims = 50)
dev.off()

seu <- RunUMAP(seu, dims = 1:40)
seu <- FindNeighbors(seu, reduction = "pca", dims = 1:40)
seu <- FindClusters(seu, resolution = 0.1)

DefaultAssay(seu) <- "RNA"
seu[['integrated']] <- NULL

seu <- RenameIdents(seu, 
                    `1`= "Neuro",`7`= "Neuro",`8`= "Neuro",`10`= "Neuro",`11`= "Neuro",`13`= "Neuro",`14`= "Neuro",`16`= "Neuro",`5`= "Neuro",`3`= "Neuro",`6`= "Neuro",`15`= "Neuro",
                    `2`= "Astro",
                    `9` = "Micro",
                    `0` = "Oligo",
                    `4` = "OPC",
                    `12` = "BVC"
)

saveRDS(seu, "Final.RDS")



# ===================================================================================================================
# iii) Association of gene expression with sTREM1 PGS ####
# ===================================================================================================================
library(Seurat)
library(stringr)
library(MAST)
library(scuttle)
set.seed(100)
setwd("/scratch/PI/boip/hyebin/Cohorts/UKBBN_snRNAseq/sTREM1")

seu <- readRDS("Rdata/Final.RDS")

# Add sTREM1 polygenic score and PCs to seurat object's metadata
PRS <- read.table("UKBBN_sTREM1_PGS.sscore", h = T)
PC <- read.table("PCA_vector.txt", h = F)
PC <- PC[c(1:4)]
names(PC) <- c("IID","PC1","PC2","PC3")

PRS <- merge(PRS, PC, by = "IID")
names(PRS) <- c("BB_NO","SCORE1_SUM","PC1","PC2","PC3")
PRS$orig.ident <- paste("S", PRS$BB_NO, sep = "")

meta <- seu@meta.data
meta <- meta[,names(meta) %in% c("orig.ident","rownames","Age","Sex","PMD")]
rownames(meta) <- NULL
meta <- unique(meta)

metaID <- unique(meta$orig.ident)
PRSID <- unique(PRS$orig.ident)

PRS <- PRS[PRS$orig.ident %in% metaID,]

meta <- merge(meta, PRS, by = "orig.ident")
meta.final <- meta[c(1, 6:9)]

newmeta <- seu@meta.data
newmeta <- newmeta[c(1)]
newmeta$rownames <- row.names(newmeta)
newmeta_merged <- merge(newmeta, meta.final, by = "orig.ident")
row.names(newmeta_merged) <- newmeta_merged$rownames

seu <- AddMetaData(seu, newmeta_merged) 

# Association analysis between sTREM1 polygenic score and gene expression in each cell type:

celltypes <- c("Neuro","Astro","Micro","Oligo","OPC","BVC")

for (i in celltypes){
  set.seed(100)
  
  ss <- subset(seu, idents = i)
  
  counts <- ss@assays$RNA@counts
  metadata <- ss@meta.data
  metadata$orig.ident <- factor(ss$orig.ident)
  
  sce <- SingleCellExperiment(assays = list(counts = counts), colData = metadata)
  
  percell <- perCellQCMetrics(sce)
  colData(sce) <- cbind(colData(sce), percell)
  sce$is_outlier <- isOutlier(metric = sce$total, nmads = 2, type = "both", log = TRUE)
  sce <- sce[, !sce$is_outlier]
  sce <- sce[rowSums(counts(sce) > 1) >= 50, ]
  
  sce <- logNormCounts(sce)
  sca <- MAST::SceToSingleCellAssay(sce, class = "SingleCellAssay")
  
  cellular_detection_rate <-colSums(assay(sca) > 0)
  colData(sca)$cngeneson <- scale(cellular_detection_rate)
  colData(sca)$SCORE1_SUM <- as.numeric(colData(sca)$SCORE1_SUM)
  colData(sca)$Age <- as.numeric(colData(sca)$Age)
  colData(sca)$Sex <- as.factor(colData(sca)$Sex)
  colData(sca)$PMD <- as.numeric(colData(sca)$PMD)
  colData(sca)$PC1 <- as.numeric(colData(sca)$PC1)
  colData(sca)$PC2 <- as.numeric(colData(sca)$PC2)
  colData(sca)$PC3 <- as.numeric(colData(sca)$PC3)
  
  test <- zlm( ~ SCORE1_SUM + Age + Sex + PMD + PC1 + PC2 + PC3 + cngeneson, sca = sca, exprs_value = 'logcounts') 
  
  summaryLRT <- summary(test, doLRT='SCORE1_SUM')
  output <- merge(
    summaryLRT$datatable[contrast=='SCORE1_SUM' & component=='H', .(primerid, `Pr(>Chisq)`)],
    summaryLRT$datatable[contrast=='SCORE1_SUM' & component=='logFC', .(primerid, coef, ci.hi, ci.lo)],
    by = 'primerid')
  
  output[,fdr:=p.adjust(`Pr(>Chisq)`, 'fdr')]
  
  write.table(output, paste0("sTREM1_PGS_associated_genes_zlm_",celltypes[i],".txt"), quote = F)
}

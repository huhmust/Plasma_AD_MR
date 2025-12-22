library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)
library(SoupX)
library(SeuratWrappers)
library(sctransform)
library(glmGamPoi)
set.seed(100)
setwd("~/Cd11b_scRNAseq")

info <- read.table("sample_info.txt", h=T)

seu_list <- list()

for (i in 1:nrow(info)){
  sp <- load10X(paste0("3_output_GRCm39/Output_", info[i,1], "/outs")) 
  sp <- autoEstCont(sp, tfidfMin = 0.9) 
  counts <- adjustCounts(sp, roundToInt = T)
  
  # Only include features expressed in at least 3 cells
  seu <- CreateSeuratObject(counts, min.cells = 3) 
  
  seu$percent.mt <- PercentageFeatureSet(seu, pattern = "^mt-")
  
  png(paste0("Plots/VlnPlots/VlnPlot_", info[i,1], "_before.png"), h = 20 , w = 20, res = 100, units = "cm")
  print(VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1))
  dev.off()
  
  seu <- subset(seu, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & nCount_RNA < 20000 & percent.mt < 5)
  
  png(paste0("Plots/VlnPlots/VlnPlot_", info[i,1], "_post.png"), h = 20 , w = 20, res = 100, units = "cm")
  print(VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1))
  dev.off()
  
  counts <- GetAssayData(seu, layer = "counts", assay = "RNA")
  seu <- CreateSeuratObject(counts, project = info[i, 1])
  
  # Add metadata
  seu$Geno <- info$Geno[i]
  seu$Age <- info$Age[i]
  seu$Sex <- info$Sex[i]
  seu$Treatment <- info$Treatment[i]
  
  seu <- RenameCells(seu, add.cell.id = info[i, 1])
  
  #Add Seurat objects to a list
  seu_list[[i]] <- seu
}

obj <- merge(seu_list[[1]], y = c(seu_list[[2]],seu_list[[3]],seu_list[[4]],seu_list[[5]],seu_list[[6]],seu_list[[7]],seu_list[[8]],seu_list[[9]],seu_list[[10]],seu_list[[11]]))

obj <- SCTransform(obj)
obj <- RunPCA(obj)

options(future.globals.maxSize = 3e+10)
obj.1 <- IntegrateLayers(
  object = obj, 
  method = RPCAIntegration,
  normalization.method = "SCT")

png("Plots/Basic/obj.1_elbowplot.png", h = 6, w = 15, units = "cm", res = 600)
ElbowPlot(obj.1, ndims = 50) + 
  ylim(0,NA) +
  geom_hline(yintercept = c(1.5), col = "red", linewidth = 0.3) + 
  geom_vline(xintercept = c(12,15,18), col = "blue", linewidth = 0.3)
dev.off()

png("Plots/Basic/obj.1_PCA_heatmap.png", h = 60, w = 50, units = "cm", res = 300)
DimHeatmap(obj.1, dims = 1:20, cells = 400, balanced = TRUE)
dev.off()

png("Plots/Basic/obj.1_PCA_heatmap2.png", h = 60, w = 50, units = "cm", res = 300)
DimHeatmap(obj.1, dims = 21:40, cells = 400, balanced = TRUE)
dev.off()

obj.2 <- obj.1

obj.2 <- FindNeighbors(obj.2, reduction = "integrated.dr", dims = 1:19)
obj.2 <- FindClusters(obj.2, resolution = 0.8)
obj.2 <- RunUMAP(obj.2, reduction = "integrated.dr", dims = 1:19)

allgenes <- rownames(obj.2)
obj.2$ngeneson <- scale(obj.2$nFeature_RNA/length(allgenes))

obj.2$group <- paste(obj.2$Geno, obj.2$Treatment, sep ="_")

png("Plots/Basic/obj.2_UMAP_SCT_rpca.png", h = 30, w = 35, units = "cm", res = 300)
DimPlot(obj.2,reduction = "umap",group.by = c("group","Geno","Treatment","batch","SCT_snn_res.0.8"), combine = T, label = T, raster = T)
dev.off()

png("Plots/Basic/obj.2_UMAP_split_group_SCT_rpca.png", h = 12, w = 65, units = "cm", res = 300)
DimPlot(obj.2, reduction = "umap", split.by = "group", combine = T, label = F, raster = T)
dev.off()

png("Plots/Basic/obj.2_Dotplot_SCT_rpca.png", h = 25, w = 45, units = "cm", res = 300)
DotPlot(obj.2, group.by = "SCT_snn_res.0.8",
        features = unique(c(
          "Hexb","Siglech","P2ry12","Hexb","P2ry13","Cx3cr1","Nav3","Nav2","Tmem119","Cd33",
          "Srgap2","Selplg","Clec7a","Ifit3","Top2a","Ubc","Icam1","Marcksl1","Nr4a1","Rps26",
          "Fcer1g","Atp5e","Ccl2","Ccr2","S100a4","Ear2","Flt3","Clec4b1","Mgl2","Tnip3",
          "Cd209a","Slamf7","Clec9a","Clec10a","Clec12a","Wdfy4","Lyz2","Apoc2","Ace","Clec4a3",
          "Gngt2", "Fcgr3","Cd14", "Mrc1","Pf4","Cd163","Siglec1","Cbr2","Lyve1","Cd209a",
          "Cd209f","H2-Ab1","H2-Aa","H2-Eb1", "Flt3"
        )), scale = T) + coord_fixed(ratio = 1) +
  geom_point(aes(size=pct.exp),shape=21,color="black",stroke=0.5) +
  scale_size(limits = c(0,100), range = c(0, 7), breaks = c(0,50,100)) +
  scale_color_gradientn(colors = c("dodgerblue2", "white","#FF8585", "red2")) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
dev.off()

png("Plots/Basic/obj.2_ncount_vlnplot_SCT_rpca.png", h = 20, w = 20, units = "cm", res = 300)
VlnPlot(obj.2, features = c("nCount_RNA")) + theme(legend.position = "None")
dev.off()

Idents(obj.2) <- obj.2$SCT_snn_res.0.8

obj.3 <- obj.2
obj.3 <- RenameIdents(obj.3, 
                      `0` = "Micro", `1` = "Micro", `2` = "Micro", `3` = "Micro", `4` = "Micro",
                      `5` = "Micro", `6` = "Micro", `7` = "Micro", `8` = "Micro", `9` = "Micro",
                      `10` = "Micro", `11` = "Micro", `12` = "Micro", `13` = "Micro", `14` = "Micro",
                      `15` = "Micro", `16` = "Micro", `19` = "Micro", `23` = "Micro",
                      `17` = "Macro",`18` = "Macro",`25` = "Macro",`27` = "Macro"
)
obj.3$celltypes <- Idents(obj.3)

# Subcluster analysis ####
obj.4 <- subset(obj.3, subset = celltypes %in% c("Micro", "Macro"))

obj.4_list <- SplitObject(obj.4, split.by = "orig.ident")
obj.4_list2 <- list()

for (i in 1:11){
  grab <- obj.4_list[[i]]
  grab2 <- GetAssayData(object = grab, assay = "RNA", layer = "count")
  grab3 <- CreateSeuratObject(grab2, project = grab$orig.ident[1])
  grab3$Geno <- grab$Geno
  grab3$Treatment <- grab$Treatment
  grab3$group <- grab$group
  grab3$percent.mt <- PercentageFeatureSet(grab3, pattern = "^mt-")
  obj.4_list2[[i]] <- grab3
}

obj.5 <- merge(obj.4_list2[[1]], y = c(obj.4_list2[[2]],obj.4_list2[[3]],obj.4_list2[[4]],obj.4_list2[[5]],obj.4_list2[[6]],obj.4_list2[[7]],obj.4_list2[[8]],obj.4_list2[[9]],obj.4_list2[[10]],obj.4_list2[[11]]))

obj.6 <- SCTransform(obj.5, vars.to.regress = "percent.mt", clip.range = c(-7,7))
obj.6 <- RunPCA(obj.6)

options(future.globals.maxSize= 3e+10)
obj.6 <- IntegrateLayers(object = obj.6, method = RPCAIntegration, normalization.method = "SCT")

png("Plots/clipres/obj.6_elbowplot.png", h = 8, w = 14, units = "cm", res = 300)
print(ElbowPlot(obj.6, ndims = 50) + 
        geom_hline(yintercept = 2, col = "red", linewidth = 0.3) + 
        ylim(0,20) + 
        geom_vline(xintercept = 15, col = "red", linewidth = 0.3))
dev.off()

png("Plots/clipres/obj.6_PCA_heatmap.png", h = 60, w = 50, units = "cm", res = 300)
print(DimHeatmap(obj.6, dims = 1:21, cells = 400, balanced = TRUE))
dev.off()

png("Plots/clipres/obj.6_PCA_heatmap2_clip.res.png", h = 60, w = 50, units = "cm", res = 300)
print(DimHeatmap(obj.6, dims = 22:42, cells = 400, balanced = TRUE))
dev.off()

allgenes <- rownames(obj.6)
obj.6$ngeneson <- scale(obj.6$nFeature_RNA/length(allgenes))

for (i in seq(0.1, 1, 0.5)){
  obj.6 <- FindNeighbors(obj.6, reduction = "integrated.dr", dims = 1:28)
  obj.6 <- FindClusters(obj.6, resolution = i)
  obj.6 <- RunUMAP(obj.6, reduction = "integrated.dr", dims = 1:28)
}

obj.6 <- PrepSCTFindMarkers(obj.6)

obj.7 <- obj.6
Idents(obj.7) <- obj.7$SCT_snn_res.0.1

obj.7 <- RenameIdents(obj.7, '0' = "IEM",'1' = "HM",'2' = "DAM",'3' = "HM", '4' = "RM",'5' = "Macro",'6' = "IRM")
obj.7$celltypes <- Idents(obj.7)
obj.7$celltypes <- as.character(obj.7$celltypes)
obj.7$celltypes <- ifelse(obj.7$SCT_snn_res.0.5 %in% 12, "Macro", obj.7$celltypes)
obj.7$celltypes <- ifelse(obj.7$SCT_snn_res.0.5 %in% 14, "PM", obj.7$celltypes)
obj.7$celltypes <- factor(obj.7$celltypes, levels = c("HM","IEM","DAM","RM","IRM","PM","Macro"))
Idents(obj.7) <- obj.7$celltypes 

saveRDS(obj.7, "Rdata/obj.7.RDS")

# DE analysis 
Idents(obj.7) <- paste(obj.7$celltypes, obj.7$group, sep = "_")
celltypes <- c("HM","IEM","DAM","RM","IRM","PM","Macro")

for (i in 1:7){
  fm <- FindMarkers(obj.7, 
                    ident.1 = paste(celltypes[i],"_APP_sTREM1", sep = ""), 
                    ident.2 = paste(celltypes[i],"_APP_Con", sep = ""), 
                    logfc.threshold = 0, 
                    min.pct = .1, 
                    test.use = "MAST", 
                    latent.vars = "ngeneson")
  write.table(fm, paste0("FindMarkers_output/FindMarkers_MAST_APP_sTR_vs_Con_", celltypes[i],".txt"), row.names = T, quote = F)
}

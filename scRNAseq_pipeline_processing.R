#1. processing ----
##libraries ----
#(setwd("C:/project"))
library(tidyverse)
library(dplyr)
library(viridis)
library(viridisLite)
library(RColorBrewer)
library(Seurat)
library(SeuratObject)
library(reshape2)
library(scDblFinder)
library(pheatmap)
library(SingleCellExperiment)
library(tidyr)
library(scRepertoire)
library(readxl)
library(DESeq2)
library(SummarizedExperiment)
library(GSEABase)
library(GSVA)
library(ggbiplot)
library(glmGamPoi)
library(scuttle)
library(limma)
library(SingleR)
library(celldex)
library(scRNAseq)
library(rstatix)
library(sctransform)
library(SeuratDisk)

sessionInfo()

##metadata----
sampleSet <- read.csv(file = "sampleset.csv"); sampleSet$X <- NULL
meltedManifest <- melt(sampleSet, id.vars = "Biolegend.link", measure.vars = c("Sort1"))
meltedManifest <- meltedManifest[which(meltedManifest$value != ""),]
rm(meltedManifest)

##A. PreIntegration----
###----merge----

readData <- function(object.out, object)
{
  #new assay to store ADT information
  adt_object <- object.out$`Antibody Capture`
  adt_object@Dimnames[[1]]
  
  #remove HTOs from ADT panel 
  
  adt_object@Dimnames[[1]][grep("Pretransplant", adt_object@Dimnames[[1]])] <- "TotalSeq-C0251-anti-human-Hashtag-1-Antibody"  
  adt_object@Dimnames[[1]][grep("D12", adt_object@Dimnames[[1]])] <- "TotalSeq-C0252-anti-human-Hashtag-2-Antibody"  
  adt_object@Dimnames[[1]][grep("D21", adt_object@Dimnames[[1]])] <- "TotalSeq-C0253-anti-human-Hashtag-3-Antibody"  
  adt_object@Dimnames[[1]][grep("D28", adt_object@Dimnames[[1]])] <- "TotalSeq-C0254-anti-human-Hashtag-4-Antibody"  
  adt_object@Dimnames[[1]][grep("D35", adt_object@Dimnames[[1]])] <- "TotalSeq-C0255-anti-human-Hashtag-5-Antibody"  
  adt_object@Dimnames[[1]][grep("D42", adt_object@Dimnames[[1]])] <- "TotalSeq-C0256-anti-human-Hashtag-6-Antibody"  
  adt_object@Dimnames[[1]][grep("D49", adt_object@Dimnames[[1]])] <- "TotalSeq-C0257-anti-human-Hashtag-7-Antibody"  
  adt_object@Dimnames[[1]][grep("D60", adt_object@Dimnames[[1]])] <- "TotalSeq-C0258-anti-human-Hashtag-8-Antibody"  
  
  adt_assay_object <- adt_object[setdiff(rownames(x = adt_object),grep("Hashtag",adt_object@Dimnames[[1]], value=T )), ] #list HTOs so that they are removed from ADT assay 
  adt_assay_object <- CreateAssayObject(counts = adt_assay_object)
  
  #add assay to previously created Seurat object
  object[["ADT"]] <- adt_assay_object
  
  #add HTO as separate assay
  HTO_assay_object <- adt_object[intersect(rownames(x = adt_object),grep("Hashtag",adt_object@Dimnames[[1]], value=T )), ] #list HTOs 
  HTO_assay_object <- CreateAssayObject(counts = HTO_assay_object)
  
  #add assay to previously created Seurat object
  object[["HTO"]] <- HTO_assay_object
  return(object)
}

object.out <- Read10X(data.dir = "C:/project/actCD4plusCD8/") #folder containing filtered barcodes.tsv.gz; features.tsv.gz; matrix.mtx.gz
object <- CreateSeuratObject(counts = object.out$`Gene Expression`)
object <- readData(object.out, object)

object@meta.data$orig.ident <- "actCD4plusCD8"

object.out <- Read10X(data.dir = "C:/project/CD3/") #folder containing filtered barcodes.tsv.gz; features.tsv.gz; matrix.mtx.gz
object.1 <- CreateSeuratObject(counts = object.out$`Gene Expression`)
object.1 <- readData(object.out, object.1)

object.1@meta.data$orig.ident <- "CD3"

object.out <- Read10X(data.dir = "C:/project/Tfh/") #folder containing filtered barcodes.tsv.gz; features.tsv.gz; matrix.mtx.gz
object.2 <- CreateSeuratObject(counts = object.out$`Gene Expression`)
object.2 <- readData(object.out, object.2)

object.2@meta.data$orig.ident <- "Tfh"

object <- merge(object, y = c(object.1, object.2), add.cell.ids = c("actCD4plusCD8", "CD3", "Tfh"))
object

#check you see the full list of IDs
head(colnames(object))
tail(colnames(object))

#check ADT and HTO names
rownames(object[["ADT"]]);  rownames(object[["HTO"]])

setwd("C:/project")
#saveRDS(object, file="object_filtered_A.rds")
rm(object)

object1234 <- readRDS("object_filtered_A.rds")

###----demultiplex ----
b <- as.data.frame(object1234@assays[["HTO"]]@counts)
b <- b %>%
  mutate(across(where(is.numeric), ~ .x + 1))
object1234@assays[["HTO"]]@counts <- as.matrix(b)

object_filtered <- object1234

object <- NormalizeData(object_filtered, assay = "HTO", normalization.method = "CLR")

object <- HTODemux(object, assay = "HTO", positive.quantile = 0.99)

table(object$HTO_classification.global) 
table(object$HTO_maxID) 
Idents(object) <- "HTO_maxID"

#add in the correct values for HTOs based on sample
metaDat <- object@meta.data
metaDat$subject <- "blank"

metaDat$subject[grep("Hashtag-1", metaDat$HTO_maxID)] <- "Pretransplant"
metaDat$subject[grep("Hashtag-2", metaDat$HTO_maxID)] <- "D12"
metaDat$subject[grep("Hashtag-3", metaDat$HTO_maxID)] <- "D21"
metaDat$subject[grep("Hashtag-4", metaDat$HTO_maxID)] <- "D28"
metaDat$subject[grep("Hashtag-5", metaDat$HTO_maxID)] <- "D35"
metaDat$subject[grep("Hashtag-6", metaDat$HTO_maxID)] <- "D42"
metaDat$subject[grep("Hashtag-7", metaDat$HTO_maxID)] <- "D49"
metaDat$subject[grep("Hashtag-8", metaDat$HTO_maxID)] <- "D60"

object <- AddMetaData(object, metaDat)

VlnPlot(object, features = "nCount_HTO", pt.size = 0.1, log = TRUE)  + labs(title = "object") +  NoLegend() + 
  geom_hline(yintercept = 6)+ scale_y_continuous(limits = c(1,100000), trans = "log10")

###----QC----
#The % of UMI mapping to MT-genes is a common scRNA-seq QC metric 
#mtDNA% (fraction of mitochondrial transcript counts of total transcript counts) threshold is used to filter out dead, stressed, low-quality cells in data 
mito.genes <- grep(pattern = "^MT-", x = rownames(object@assays[["RNA"]]), value = TRUE)
percent.mito <- Matrix::colSums(object@assays[["RNA"]][mito.genes, ])/Matrix::colSums(object@assays[["RNA"]])

object <- AddMetaData(object = object, metadata = percent.mito, col.name = "percent.mito") 
VlnPlot(object = object, features = c("nFeature_RNA", "nCount_RNA", "percent.mito"), ncol = 3, group.by = "orig.ident" ) 

#Since there is a rare subset of cells with an outlier level of high mitochondrial percentage and also low UMI content, we filter these as well
par(mfrow = c(1, 2))
FeatureScatter(object = object, feature1 = "nCount_RNA", feature2 = "percent.mito", group.by = "orig.ident" ) + geom_hline(yintercept = 0.35) 
FeatureScatter(object = object, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by = "orig.ident") +  geom_hline(yintercept = c(25, 7500))

#Do doublets have higher nCount and nFeature and negatives have lower nCount and nFeature?
Idents(object) <- "HTO_classification.global"
RidgePlot(object, features = c("nCount_RNA", "nFeature_RNA"), log = TRUE)

#Definition for gating
object <- subset(x = object, subset = nFeature_RNA > 25 & nFeature_RNA < 7500 & percent.mito >  0 & percent.mito < 0.35) 
RidgePlot(object, features = c("nCount_RNA", "nFeature_RNA"), log = TRUE)

#perform visualization and clustering steps 
#Normalize gene expression measurements for each cell by total expression and multiply this by scale factor 10000
object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000)

#calculate the average expression and dispersion for each gene and place these into bins
#to calculate z-score for dispersion within each bin
object <- FindVariableFeatures(object, mean.function = ExpMean, dispersion.function = LogVMR, mean.cutoff = c(0.1, 8), dispersion.cutoff = c(1, Inf))

#removing unwanted sources of variation (technical noise, batch effects, biological sources of variation)
object <- ScaleData(object, vars.to.regress = c("nCount_RNA", "percent.mito"))

#perform linear dimensional reduction
object <- RunPCA(object, verbose = FALSE)

# Examine and visualize PCA results a few different ways
DimPlot(object = object, reduction = "pca")
DimHeatmap(object = object, reduction = "pca", dims = 1:6, cells = 500, balanced = TRUE)
ElbowPlot(object)

object <- FindNeighbors(object, dims = 1:20) #adjust based on elbow plot
object <- FindClusters(object, resolution = 0.8, verbose = FALSE)
object <- RunUMAP(object, dims = 1:20) #adjust based on elbow plot

DimPlot(object, label = TRUE, group.by = "seurat_clusters")

p1 <- DimPlot(object, label = TRUE, group.by = "seurat_clusters", split.by="subject", ncol=2); p1 & theme(panel.border = element_rect(colour = "black", fill=NA, linewidth=0.25)) 

#Normalize ADT data
object <- NormalizeData(object, normalization.method = "CLR", margin = 2, assay = "ADT") 
object <- ScaleData(object, assay = "ADT")

###----Find doublets----
DefaultAssay(object) <- "RNA"

#remove negatives from object
Idents(object) <- "HTO_classification.global"
object <- subset(object, idents = "Negative", invert = TRUE)
table(object$HTO_classification.global) 

#saveRDS(object, "object_A.rds")

###----Filter out doublets----

#CD19 vs CD3 gene expression before filtering out doublets <- double-check but should all be T cells
FeatureScatter(object, feature1 = "CD3E", feature2 = "CD19", group.by = "orig.ident") + NoLegend() 

rm(object, object_filtered, metaDat, mito.genes, percent.mito, s1, batch1, batch1.2, batch1a, batch1b, batch1c, batch1d, comb2, comb3, orig.meta, orig.meta.2, b, p1, object_filtered_2, object.1,object.2,object.3,object.out, readData, sce.object, object1234)

##B. Integration----
#Here, adds an assay more honed to variable features which could be useful

#reading in pre-processed objects and identifying each lane
(setwd("C:/project"))
mergedObject <- readRDS(file = "object_A.rds")

###----integrating lanes ----
mergedObject$orig.ident <- as.factor(mergedObject$orig.ident)
levels(mergedObject$orig.ident)
DefaultAssay(mergedObject) <- "RNA"

# split the dataset into a list of the seurat objects
mergedObject <- SplitObject(mergedObject, split.by = "orig.ident")

# normalize using SCTransform and identify variable features for each dataset independently; this single command replaces NormalizeData(), ScaleData(), and FindVariableFeatures()
mergedObject <- lapply(X = mergedObject, FUN = SCTransform, method = "glmGamPoi")

# select features that are repeatedly variable across datasets for integration run PCA on each dataset using these features
#Run the PrepSCTIntegration() function prior to identifying anchors
features <- SelectIntegrationFeatures(object.list = mergedObject, nfeatures = 5000)
mergedObject <- PrepSCTIntegration(object.list = mergedObject, anchor.features = features)
mergedObject <- lapply(X = mergedObject, FUN = RunPCA, features = features)

DefaultAssay(mergedObject$`Tfh`) #just to check; should be SCT

#Identify anchors using the FindIntegrationAnchors() function (takes a list of Seurat objects as input) and use these anchors to integrate the two datasets together with IntegrateData().
immune.anchors <- FindIntegrationAnchors(object.list = mergedObject, normalization.method = "SCT", 
                                         reference = c(1),  #reference datasets help speed up process, will reference first dataset in list 
                                         anchor.features = features, 
                                         dims = 1:20, 
                                         reduction = "rpca", 
                                         k.anchor = 20)
rm(mergedObject) #save space

mergedObject.integrated.sct <- IntegrateData(anchorset = immune.anchors, normalization.method = "SCT")

mergedObject.integrated.sct <- RunPCA(mergedObject.integrated.sct)
mergedObject.integrated.sct <- RunUMAP(mergedObject.integrated.sct,reduction = "pca", dims = 1:20)
mergedObject.integrated.sct <- FindNeighbors(mergedObject.integrated.sct, reduction = "pca", dims = 1:20)
mergedObject.integrated.sct <- FindClusters(mergedObject.integrated.sct, resolution = 0.5)

table(mergedObject.integrated.sct$orig.ident)

p1 <- DimPlot(mergedObject.integrated.sct, label=T, raster = FALSE);p1

library(devtools)
library(Azimuth)
library(SeuratDisk)
library(SeuratData)
library(patchwork)
library(pbmcref.SeuratData)

mergedObject.integrated.sct <- RunAzimuth(query=mergedObject.integrated.sct, reference = "pbmcref")
#saveRDS(mergedObject.integrated.sct, file="mergedObject.integrated.sct.azmiuth.rds")

Idents(mergedObject.integrated.sct) <- "predicted.celltype.l1"
table(mergedObject.integrated.sct$predicted.celltype.l1)

p2 <- DimPlot(mergedObject.integrated.sct, group.by = "predicted.celltype.l1", label = TRUE, label.size = 3, raster=F); p2
p1 + p2

metaDat <- mergedObject.integrated.sct@meta.data
metaDat$rownames <- rownames(metaDat)

#make sure you see all samples
table(mergedObject.integrated.sct$orig.ident)

rm(mergeMeta, metaDat, immune.anchors)

#final merged dataset
#saveRDS(mergedObject.integrated.sct, file = "azimuth_mergedObject.integrated.sct.rds") 

#read in object
mergedObject.integrated.sct <- readRDS(file ="azimuth_mergedObject.integrated.sct.rds")

###----set up TCR ----
setwd("C:/project/contig_annotations")
suppressMessages(library(scRepertoire))

object1_TCR <- read.csv("TCR/actCD4plusCD8filtered_contig_annotations.csv")
object2_TCR <- read.csv("TCR/CD3filtered_contig_annotations.csv")
object3_TCR <- read.csv("TCR/Tfhfiltered_contig_annotations.csv")

contig_list_TCR <- list(object1_TCR, object2_TCR, object3_TCR)

combined_TCR <- combineTCR(contig_list_TCR, 
                           samples =  c("object1","object2","object3"),
                           ID = c("actCD4plusCD8", "CD3","Tfh"))

#adjust connector and num_connects based on barcode format
for (i in seq_along(combined_TCR)) {
  combined_TCR[[i]] <- stripBarcode(combined_TCR[[i]], 
                                    column = 1, connector = "_", num_connects = 3)
}

#see barcode format
View(combined_TCR$object1_Tfh$barcode)

(setwd("C:/project"))
mergedObject.integrated.sct.TCR <- readRDS("azimuth_mergedObject.integrated.sct.rds")
view(mergedObject.integrated.sct.TCR)

setwd("C:/project/contig_annotations")

#adding the barcode_prefix to be the same as in mergedObject.integrated.sct
combined_TCR$object1_actCD4plusCD8$barcode_prefix <- "actCD4plusCD8"
combined_TCR$object2_CD3$barcode_prefix <- "CD3"
combined_TCR$object3_Tfh$barcode_prefix <- "Tfh"

View(combined_TCR)

for (i in seq_along(combined_TCR)) {
  combined_TCR[[i]] <- combined_TCR[[i]]  %>% unite('barcode',barcode_prefix, barcode, remove=T)
}
View(combined_TCR)

#adding more meta data to combined
data_to_add <- rownames_to_column(mergedObject.integrated.sct.TCR@meta.data, "barcodes")
data_to_add <- data_to_add[,c("barcodes","HTO_maxID")] %>% as.data.frame()
colnames(data_to_add) <- c("barcode","HTO_maxID")
for (i in seq_along(combined_TCR)) {
  combined_TCR[[i]] <- left_join(combined_TCR[[i]], data_to_add, by = "barcode")}

#saveRDS(combined_TCR, file="combined_TCR.rds")

rm(contig_list_TCR, object1_TCR, object2_TCR, object3_TCR, combined_TCR, data_to_add, i, mergedObject.integrated.sct.TCR)

##C. PostIntegration----
###----TCR ----
setwd("C:/project/contig_annotations")
combined_TCR_1 <- readRDS(file = "combined_TCR.rds")

a <- combined_TCR_1[["object1_actCD4plusCD8"]]
b <- combined_TCR_1[["object2_CD3"]]
c <- combined_TCR_1[["object3_Tfh"]]

x <- rbind(a,b,c)

#write.csv(x, "TCRclonotypes.csv")

list.receptors.TCR <- c(combined_TCR_1)

#use the object of interest (integrated object, Bcells, cd8t, etc.) to query into the TCRs; pulls out the TCR sequences for cells with matching barcodes in the object of interest

#change directory if the object of interest is stored separately from the contig_annotations
setwd("C:/project")
seurat_obj <- readRDS(file = "azimuth_mergedObject.integrated.sct.rds")

#only interested in Tfh
#seurat_obj <- subset(seurat_obj, orig.ident == "Tfh")

setwd("C:/project/contig_annotations")

combined.object.TCR <-combineExpression(list.receptors.TCR,
                                        seurat_obj,
                                        group.by="ID",
                                        cloneCall="strict",
                                        proportion=T)


y <- combined.object.TCR@meta.data

#write.csv(combined.object.TCR@meta.data, "TCRclonotypes_with_metadata.csv")
clonotypes <- read.csv("TCRclonotypes_with_metadata.csv")

z <- merge(y, x, by= "barcode", all.x = "TRUE")

#write.csv(x, file="TCRclonotypes-combineTCR.csv")
#write.csv(y, file="TCRclonotypes-combineExpression-objectmetadata.csv")
#write.csv(z, file="TCRclonotypes-all.csv")

#see TCR information in the right-hand columns
View(combined.object.TCR@meta.data[,31:37])

#final merged dataset with TCRs added 
#saveRDS(combined.object.TCR, file = "mergedObject.integrated.sct.TCR.rds") 

#save tfh TCRs
#write.csv(combined.object.TCR@meta.data, "tfhTCR.csv")

colorblind_vector <- colorRampPalette(rev(c("#0D0887FF", "#47039FFF", 
                                            "#7301A8FF", "#9C179EFF", "#BD3786FF", "#D8576BFF",
                                            "#ED7953FF","#FA9E3BFF", "#FDC926FF", "#F0F921FF")))

DimPlot(combined.object.TCR, group.by = "cloneType", raster=F) +
  scale_color_manual(values = colorblind_vector(5), na.value="grey") + 
  theme(plot.title = element_blank())

ggplot(combined.object.TCR@meta.data, aes(fill=factor(cloneType), x=subject,), raster=F) + geom_bar(position="fill")+theme_classic()+labs(y = "Count", x = "Cluster") + 
  scale_fill_manual(values = colorblind_vector(5), na.value="grey")

rm(list= ls())

#look at all groups, all timepoints
mergedObject.integrated.sct$ident_day<-paste(mergedObject.integrated.sct$orig.ident, mergedObject.integrated.sct$subject, sep = "_")

p2 <- DimPlot(mergedObject.integrated.sct, group.by = "seurat_clusters",split.by="ident_day",label = TRUE, ncol=2, repel=T); p2 & theme(panel.border = element_rect(colour = "black", fill=NA, size=0.25))
p1 & p2 & DarkTheme(legend.position = 'none')

#7. k data ----
##Processing (convert object in python beforehand)----
#LNK
object.out <- Read10X(data.dir = "C:/project/py/subadata_LNK/") #folder containing filtered barcodes.tsv.gz; features.tsv.gz; matrix.mtx.gz
object <- CreateSeuratObject(counts = object.out)

object@meta.data$ident <- "LNK"

metadata <- read.csv("metadata.csv")

meta <- object@meta.data
meta$x <- rownames(meta)

metadata$x <- metadata$X

meta2 <- merge(meta, metadata, by="x")

rownames(meta2) <- meta2$x

object@meta.data <- meta2

setwd("C:/project/py")
#saveRDS(object, file="lnk.rds")
object <- readRDS("lnk.rds")

#B
setwd("C:/project/py/subadata_B")

object.out <- Read10X(data.dir = "C:/project/py/subadata_B/") #folder containing filtered barcodes.tsv.gz; features.tsv.gz; matrix.mtx.gz
object <- CreateSeuratObject(counts = object.out)
metadata <- read.csv("metadata.csv")

object@meta.data$ident <- "B"

meta <- object@meta.data
meta$x <- rownames(meta)

metadata$x <- metadata$X

meta2 <- merge(meta, metadata, by="x")

rownames(meta2) <- meta2$x

object@meta.data <- meta2

setwd("C:/project/py/")
#saveRDS(object, file="b.rds")
object <- readRDS("b.rds")

#PBMC
setwd("C:/project/py/PBMC_main_cell_types")

object.out <- Read10X(data.dir = "C:/project/py/PBMC_main_cell_types/") #folder containing filtered barcodes.tsv.gz; features.tsv.gz; matrix.mtx.gz
object <- CreateSeuratObject(counts = object.out, project = "xeno")
metadata <- read.csv("metadata.csv")

object@meta.data$ident <- "PBMC"

meta <- object@meta.data
meta$x <- rownames(meta)

metadata$x <- metadata$X

meta2 <- merge(meta, metadata, by="x")

rownames(meta2) <- meta2$x

object@meta.data <- meta2

setwd("C:/project/py/")
#saveRDS(object, file="pbmc.rds")
object <- readRDS("pbmc.rds")

setwd("C:/project/py/PBMC_main_cell_types")

object.out <- Read10X(data.dir = "C:/project/py/PBMC_main_cell_types/")

object <- CreateSeuratObject(counts = object.out, project = "xeno")
metadata <- read.csv("metadata.csv")

object <- AddMetaData(object, metadata, col.name=NULL)

###----QC----
#The % of UMI mapping to MT-genes is a common scRNA-seq QC metric 
#mtDNA% (fraction of mitochondrial transcript counts of total transcript counts) threshold is used to filter out dead, stressed, low-quality cells in data 
mito.genes <- grep(pattern = "^MT-", x = rownames(object@assays[["RNA"]]), value = TRUE)
percent.mito <- Matrix::colSums(object@assays[["RNA"]][mito.genes, ])/Matrix::colSums(object@assays[["RNA"]])

object <- AddMetaData(object = object, metadata = percent.mito, col.name = "percent.mito") 
VlnPlot(object = object, features = c("nFeature_RNA", "nCount_RNA", "percent.mito"), ncol = 3, group.by = "orig.ident", raster=F) 

#Since there is a rare subset of cells with an outlier level of high mitochondrial percentage and also low UMI content, we filter these as well
par(mfrow = c(1, 2))
FeatureScatter(object = object, feature1 = "nCount_RNA", feature2 = "percent.mito", group.by = "orig.ident" ) + geom_hline(yintercept = 0.0750) 
FeatureScatter(object = object, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by = "orig.ident") +  geom_hline(yintercept = c(25, 7500))

#Do doublets have higher nCount and nFeature and negatives have lower nCount and nFeature?
RidgePlot(object, features = c("nCount_RNA", "nFeature_RNA"), log = TRUE)

#perform visualization and clustering steps 
#Normalize gene expression measurements for each cell by total expression and multiply this by scale factor 10000
object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000)

#calculate the average expression and dispersion for each gene and place these into bins
#to calculate z-score for dispersion within each bin
object <- FindVariableFeatures(object, mean.function = ExpMean, dispersion.function = LogVMR, mean.cutoff = c(0.1, 8), dispersion.cutoff = c(1, Inf))

#removing unwanted sources of variation (technical noise, batch effects, biological sources of variation)
object <- ScaleData(object, vars.to.regress = c("nCount_RNA", "percent.mito"))

#perform linear dimensional reduction
object <- RunPCA(object, verbose = FALSE)

# Examine and visualize PCA results a few different ways
DimPlot(object = object, reduction = "pca", raster = F)
DimHeatmap(object = object, reduction = "pca", dims = 1:6, cells = 500, balanced = TRUE)
ElbowPlot(object)

object <- FindNeighbors(object, dims = 1:20) #adjust based on elbow plot
object <- FindClusters(object, resolution = 0.8, verbose = FALSE)
object <- RunUMAP(object, dims = 1:20) #adjust based on elbow plot

DimPlot(object, label = TRUE, group.by = "seurat_clusters", raster = F)
s1 <- DimPlot(object, group.by = "seurat_clusters",label = TRUE, raster = F) + NoLegend()

orig.meta <- object@meta.data

p1 <- DimPlot(object, label = TRUE, group.by = "seurat_clusters", split.by="orig.ident", ncol=3, raster=F); p1 & theme(panel.border = element_rect(colour = "black", fill=NA, linewidth=0.25)) + NoLegend()

p1 <- DimPlot(object, label = TRUE, group.by = "seurat_clusters", split.by="orig.ident", ncol=3, raster=F); p1 & theme(panel.border = element_rect(colour = "black", fill=NA, linewidth=0.25)) + NoLegend()

p1 <- DimPlot(object, label = TRUE, group.by = "seurat_clusters", split.by="orig.ident", ncol=3, raster=F); p1 & theme(panel.border = element_rect(colour = "black", fill=NA, linewidth=0.25)) + NoLegend()

###----scDblFinder----
sce.object <- as.SingleCellExperiment(object)
sce.object <- scDblFinder(sce.object, dbr = (0.004 * ncol(sce.object)/1000), samples="sample_id") #doublet rate of 0.4% per 1000 cells
table(sce.object$sample_id, sce.object$scDblFinder.class)
table(sce.object$scDblFinder.class)

identical(colnames(object),colnames(sce.object))

object$scDblFinder.class <- sce.object$scDblFinder.class
object$scDblFinder.score <- sce.object$scDblFinder.score
object$scDblFinder.weighted <- sce.object$scDblFinder.weighted
rm(sce.object)

object$scDblFinder.class <- factor(object$scDblFinder.class, levels=c("doublet", "singlet"))

#look at numbers of singlets and doublets using scDblFinder
object@meta.data %>%
  ggplot(aes(x= scDblFinder.class)) +
  geom_bar(aes(fill = sample_id)) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  theme(plot.title = element_text(hjust=0.5, face="bold")) +
  geom_text(aes(label = after_stat(count)), stat = "count", vjust = -1.5)

###----Filter out doublets----
# table(object$scDblFinder.class)

#CD19 vs CD3 gene expression before filtering out doublets
FeatureScatter(object, feature1 = "CD3E", feature2 = "CD19", group.by = "orig.ident") + NoLegend() 

#subset to on singlets 
#object_singlet <- subset(object, subset =  scDblFinder.class=="singlet")

#subset singlets round 2 by excluding cells that are double positive for CD19 and CD3E genes 
FeatureScatter(object, feature1 = "CD3E", feature2 = "CD19") + NoLegend() + labs(title="stim1") + geom_vline(xintercept = 0.1) +  geom_hline(yintercept = 0.1)

object_singlet.2 <- subset(object, subset = CD3E < 0.1 & CD19 > 0.1 |CD3E > 0.1 & CD19 < 0.1 | CD3E < 0.1 & CD19 < 0.1)

FeatureScatter(object_singlet.2, feature1 = "CD3E", feature2 = "CD19", group.by = "orig.ident") + NoLegend() 

#look at number of singlets
object_singlet.2@meta.data %>% 
  ggplot(aes(x=orig.ident)) + 
  geom_bar(aes(fill = sample_id)) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  theme(plot.title = element_text(hjust=0.5, face="bold")) +
  geom_text(aes(label = ..count..), stat = "count", vjust = -0.5)

#saveRDS(object_singlet.2, file = "pbmc.rds")

rm(object, object_filtered, object_singlet, object_singlet.2, metaDat, mito.genes, percent.mito, s1)
rm(batch1, batch1.2, batch1a, batch1b, batch1c, batch1d, comb2, comb3, orig.meta, orig.meta.2, b, p1, object_filtered_2)

rm(object.1,object.2,object.3,object.out, readData, sce.object, object1234)

###----Integration----

#reading in pre-processed objects and identifying each lane
(setwd("C:/project/py/PBMC_main_cell_types"))

#load in all pre-process objects per lane
mergedObject <- readRDS(file = "pbmc.rds")

####----integrating lanes----
mergedObject@meta.data$ident <- "PBMC"
mergedObject$ident <- as.factor(mergedObject$ident)
levels(mergedObject$ident)
DefaultAssay(mergedObject) <- "RNA"

# split the dataset into a list of the seurat objects
mergedObject <- SplitObject(mergedObject, split.by = "ident")

#mergedObject <- mergedObject[,unname(which(colSums(GetAssayData(mergedObject))!=0))]

# normalize using SCTransform and identify variable features for each dataset independently; this single command replaces NormalizeData(), ScaleData(), and FindVariableFeatures()
mergedObject <- lapply(X = mergedObject, FUN = SCTransform, method = "glmGamPoi")

# select features that are repeatedly variable across datasets for integration run PCA on each
# dataset using these features
#Run the PrepSCTIntegration() function prior to identifying anchors
features <- SelectIntegrationFeatures(object.list = mergedObject, nfeatures = 5000)
mergedObject <- PrepSCTIntegration(object.list = mergedObject, anchor.features = features)
mergedObject <- lapply(X = mergedObject, FUN = RunPCA, features = features)

DefaultAssay(mergedObject$`PBMC`) #just to check; should be SCT

#Identify anchors using the FindIntegrationAnchors() function (takes a list of Seurat objects as input) and use these anchors to integrate the two datasets together with IntegrateData().
immune.anchors <- FindIntegrationAnchors(object.list = mergedObject, normalization.method = "SCT", 
                                         reference = c(1),  #reference datasets help speed up process, will reference first dataset in list 
                                         anchor.features = features, 
                                         dims = 1:20, 
                                         reduction = "rpca", 
                                         k.anchor = 20)
rm(mergedObject) #save space

mergedObject.integrated.sct <- IntegrateData(anchorset = immune.anchors, normalization.method = "SCT", k.weight= 50)

mergedObject.integrated.sct <- RunPCA(mergedObject.integrated.sct)
mergedObject.integrated.sct <- RunUMAP(mergedObject.integrated.sct,reduction = "pca", dims = 1:20)
mergedObject.integrated.sct <- FindNeighbors(mergedObject.integrated.sct, reduction = "pca", dims = 1:20)
mergedObject.integrated.sct <- FindClusters(mergedObject.integrated.sct, resolution = 0.5)

table(mergedObject.integrated.sct$orig.ident)

p1 <- DimPlot(mergedObject.integrated.sct, label=T, raster = FALSE);p1

#saveRDS(mergedObject.integrated.sct,"objPBMC.rds")

mergedObject.integrated.sct <- readRDS("obj.rds")

library(devtools)
library(Azimuth)
library(SeuratDisk)
library(SeuratData)
library(patchwork)
library(pbmcref.SeuratData)

mergedObject.integrated.sct <- RunAzimuth(query=mergedObject.integrated.sct, reference = "pbmcref")
#saveRDS(mergedObject.integrated.sct, file="pbmc.mergedObject.integrated.sct.azmiuth.rds")
mergedObject.integrated.sct <- readRDS(file="C:/project/py/PBMC_main_cell_types/k.pbmc.mergedObject.integrated.sct.azmiuth.rds")

Idents(mergedObject.integrated.sct) <- "predicted.celltype.l1"
table(mergedObject.integrated.sct$predicted.celltype.l1)

p2 <- DimPlot(mergedObject.integrated.sct, group.by = "predicted.celltype.l3", label = TRUE, label.size = 3, repel = T, raster=F); p2
p1 + p2

metaDat <- mergedObject.integrated.sct@meta.data
metaDat$rownames <- rownames(metaDat)

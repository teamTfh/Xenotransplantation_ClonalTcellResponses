#libraries ----
(setwd("C:/project"))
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
library(ggpubr)

sessionInfo()

#Figure 2 ----
##2G ----

#left: clonotypic families
inputdata <- read_excel("turboGliph_input_data.xlsx", sheet = "kidney")

inputdata_nodup <- distinct(inputdata, CDR3b, .keep_all=T)
res_gliph_combined <- turboGliph::turbo_gliph(cdr3_sequences = inputdata_nodup, n_cores=1)

plot_network(clustering_output = res_gliph_combined, color_info="none", cluster_min_size=3,local_edge_color = "grey50",global_edge_color = "grey50",absolute_size=T)

#save cluster properties
x <- res_gliph_combined[["cluster_properties"]]
#write.csv(x, "kidney_turbogliph_clusters.csv")

#right: pie chart
data <- c(57,88,342)
data2 <- c("n=3+","n=2","no families formed")
data3 <- as.data.frame(cbind(data,data2))

data3$data <- as.numeric(data3$data)

data3 <- data3 %>% 
  arrange(desc(data2)) %>%
  mutate(prop = data / sum(data3$data) *100) %>%
  mutate(ypos = cumsum(prop)- 0.5*prop )

ggplot(data3, aes(x="", y=prop, fill=data2)) +
  geom_bar(stat="identity", width=1, color="white") +
  coord_polar("y", start=0) +
  theme_void() + 
  theme(legend.position="none") +
  geom_text(aes(y = ypos, label = data2), color = "black", size=5) +
  scale_fill_brewer(palette="Blues") + ggtitle("Unique clonotype distribution among kidney TCRbeta families")
#ggsave("kidney_trb_family_pie.pdf")

#Supplemental Figure 2----
setwd("C:/project")
library(tidyr)
library(readr)
library(stringr)
library(stringdist)
library(ggplot2)
library(msa)
library(magrittr)
library(ggbeeswarm)
library(tibble)
library(dplyr)
library(plotly)
library(ggtree)
library(ggrepel)
library(data.table)
library(sjPlot)
library(ggeffects)
library(lme4)

folder<-"C:/project/exportClones"
cloneset_files<-dir(folder,".tsv",full.names = T)

clonesets<-read_tsv(cloneset_files,id="fileName") %>% 
  mutate(id=str_remove_all(fileName,".*\\/|.tsv"),
         isotype=str_remove(allCHitsWithScore, "\\*.*"))

stats_clonesets<-clonesets %>%
  group_by(id) %>%
  summarise(totalCloneInSample=n(),
            totalUMIsInSample=sum(uniqueMoleculeCount))

lng_db<-read_tsv("C:/project/IM_trees.tsv") %>% 
  mutate(id=str_remove_all(fileName,".*\\/|.reassigned.clns"),
         isotype=str_remove(bestCHit,"\\*00")) %>% 
  separate("id",c("timepoint"),
           sep="_",
           remove=F) %>%
  left_join(stats_clonesets,by ="id")

metadata <- read.csv("metadata.csv")
lng_db_meta <- merge(lng_db, metadata, by.x="id", by.y="sample")
#write.csv(lng_db_meta, "im_trees.csv")

##S2G ----
bcr <- read.csv("bcr_germline_3.csv")
bcr2 <- bcr[,c("DistanceFromGermline","bestVHit","timepoint","V_timepoint")]

#without duplicates- average across duplicate tree_timepoint because sometimes they have different germline distance
y <- tapply(bcr2$DistanceFromGermline, bcr2$V_timepoint, FUN=mean)
y <- as.data.frame(y)
y$tree_timepoint <- rownames(y)
colnames(y) <- c("DistanceFromGermline_mean", "V_timepoint")
rownames(y) <- NULL
y$V_timepoint2 <- y$V_timepoint
y <- separate(data = y, col = V_timepoint2, sep = "_", into = c("left", "right"), remove=T)
colnames(y) <- c("DistanceFromGermline_mean", "V_timepoint", "V","timepoint")
y$DistanceFromGermline_mean <- as.numeric(y$DistanceFromGermline_mean)
y <- separate(data = y, col = timepoint, sep = "S0", into = c("left", "right"), remove=F)
y$left <- NULL
colnames(y) <- c("DistanceFromGermline_mean", "V_timepoint", "V","timepoint","time")
y$time <- as.numeric(y$time)

q <- table(y$V)
q <- as.data.frame(q)

y3 <- merge(y, q, by.x= "V", by.y = "Var1")
y3 <- subset(y3, Freq > 1)

#plot
ggplot(data=y3, aes(x=time, y=DistanceFromGermline_mean, group=V, color=V)) +
  geom_line() + geom_point() + ggtitle("Circulating IgH families") + ylim(0,80) + xlab("day") + ylab("Number of mutations") + theme(plot.title = element_text(hjust = 0.5)) + theme_bw() + theme(axis.line = element_line(color='black')) + theme(axis.text = element_text(colour = "black")) + theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=18),legend.text=element_text(size=6))
#ggsave("LMM_allV.pdf", height=10, width=18)

##S2H ----
#compare iRep kidney + mixcr BCR families
irep <- read.csv("bcr_iRep_kidney.csv")
bcr <- read.csv("bcr_germline_3.csv")

a <- merge(irep, bcr, by.x = "junction_aa", by.y = "aaSeqCDR3")
x <- as.data.frame(table(a$treeId))
b <- merge(a, x, by.x="treeId", by.y="Var1")
#write.csv(b, "mergedmixcrirep.csv")

#visualize by V gene
bcr2 <- b[,c("DistanceFromGermline","bestVHit","timepoint","V_timepoint")]

#without duplicates- average across duplicate tree_timepoint because sometimes they have different germline distance
y <- tapply(bcr2$DistanceFromGermline, bcr2$V_timepoint, FUN=mean)
y <- as.data.frame(y)
y$tree_timepoint <- rownames(y)
colnames(y) <- c("DistanceFromGermline_mean", "V_timepoint")
rownames(y) <- NULL
y$V_timepoint2 <- y$V_timepoint
y <- separate(data = y, col = V_timepoint2, sep = "_", into = c("left", "right"), remove=T)
colnames(y) <- c("DistanceFromGermline_mean", "V_timepoint", "V","timepoint")
y$DistanceFromGermline_mean <- as.numeric(y$DistanceFromGermline_mean)
y <- separate(data = y, col = timepoint, sep = "S0", into = c("left", "right"), remove=F)
y$left <- NULL
colnames(y) <- c("DistanceFromGermline_mean", "V_timepoint", "V","timepoint","time")
y$time <- as.numeric(y$time)

nmod_try2 <- lmer(DistanceFromGermline_mean ~ time + (1|V), data=y) 

tab_model(nmod_try2)
summary(nmod_try2)

pred.mmn30 <- ggpredict(nmod_try2, terms=c("time"))

#plot
ggplot(pred.mmn30) + geom_line(aes(x = x, y = predicted), linewidth=1.5, color='#56B4E9',alpha=0.4) + geom_ribbon(aes(x = x, ymin = conf.low, ymax = predicted), fill = "#56B4E9", alpha = 0.15) + geom_ribbon(aes(x = x, ymin = predicted, ymax = conf.high), fill = "#56B4E9", alpha = 0.15) + geom_point(data = y, aes(x = time, y = DistanceFromGermline_mean, group=V, color=V)) + geom_line(data = y, aes(x = time, y = DistanceFromGermline_mean, group=V, color=V)) + theme_classic() + ggtitle("Circulating Xenograft-derived IgH families") + xlab("day") + ylab("Number of mutations") + theme(plot.title = element_text(hjust = 0.5)) + guides(fill=guide_legend(title="V gene")) + theme(axis.line = element_line(color='black'), plot.background = element_blank(), panel.grid.minor = element_blank(), panel.grid.major = element_blank()) + theme(axis.text = element_text(colour = "black"))
#ggsave("LMM_vgene.pdf")

##S2I-J ----
bcr <- read.csv("bcr_germline_2.csv")
bcr2 <- bcr[,c("DistanceFromGermline","bestVHit","tree_timepoint","timepoint")]

#without duplicates- average across duplicate tree_timepoint because sometimes they have different germline distance
y <- tapply(bcr2$DistanceFromGermline, bcr2$tree_timepoint, FUN=mean)
y <- as.data.frame(y)
y$tree_timepoint <- rownames(y)
colnames(y) <- c("DistanceFromGermline_mean", "tree_timepoint")
rownames(y) <- NULL
y$tree_timepoint2 <- y$tree_timepoint
y <- separate(data = y, col = tree_timepoint2, sep = "_", into = c("left", "right"), remove=T)
colnames(y) <- c("DistanceFromGermline_mean", "tree_timepoint", "tree","timepoint")
y$DistanceFromGermline_mean <- as.numeric(y$DistanceFromGermline_mean)
y <- separate(data = y, col = timepoint, sep = "S0", into = c("left", "right"), remove=F)
y$left <- NULL
colnames(y) <- c("DistanceFromGermline_mean", "tree_timepoint", "tree","timepoint","time")
y$time <- as.numeric(y$time)

##S2I
y2 <- subset(y, tree == "137")

ggplot(data=y2, aes(x=time, y=DistanceFromGermline_mean, group=tree, color=tree)) + geom_line() + geom_point() + theme(legend.position="none")  + theme_classic() + ggtitle("Tree 137",subtitle="Tree 137") + xlab("day") + ylab("Number of mutations") +  theme(plot.title = element_text(hjust = 0.5)) + theme(plot.subtitle = element_text(hjust = 0.5)) + theme(axis.line = element_line(color='black'), plot.background = element_blank(), panel.grid.minor = element_blank(), panel.grid.major = element_blank()) + theme(axis.text = element_text(colour = "black")) + theme(legend.position="none") + theme(text = element_text(size = 14)) + theme(plot.subtitle = element_text(size = 18, face = "bold"))
#ggsave("tree137.pdf", height=4, width=6)

##S2J
y2 <- subset(y, tree == "2670")

ggplot(data=y2, aes(x=time, y=DistanceFromGermline_mean, group=tree, color=tree)) + geom_line() + geom_point() + theme(legend.position="none")  + theme_classic() + ggtitle("Tree 2670",subtitle="Tree 2670") + xlab("day") + ylab("Number of mutations") +  theme(plot.title = element_text(hjust = 0.5)) + theme(plot.subtitle = element_text(hjust = 0.5)) + theme(axis.line = element_line(color='black'), plot.background = element_blank(), panel.grid.minor = element_blank(), panel.grid.major = element_blank()) + theme(axis.text = element_text(colour = "black")) + scale_color_manual(values=c("#00A9FF")) + theme(legend.position="none") + theme(text = element_text(size = 14)) + theme(plot.subtitle = element_text(size = 18, face = "bold"))
#ggsave("tree2670.pdf", height = 4, width=6)

#Figure 3 ----
##3E ----
setwd("C:/project")
object <- readRDS("kcluster.rds")

p2 <- DimPlot(object, group.by = "seurat_clusters",raster=F, label = F, repel=T, pt.size = 0.25); p2 & theme_bw() &
  theme(axis.line = element_line(color='black'),
        plot.background = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank()) & ggtitle("Activated T Cells") &  theme(axis.text = element_text(colour = "black")) & labs(color = "cluster") & theme(plot.title.position = 'plot',plot.title = element_text(hjust = 0.5)) & theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) & theme(axis.line = element_line(linewidth = 0.25)); p2
#ggsave("3E2.pdf", width = 4, height = 3.5)

##3F ----
object <- readRDS("kcluster.rds")

comparisons <- list(c("0", "6"), c("0","7"), c("0","9"), c("6","7"),c("6","9"),c("7","9"))

library(ggpubr)

VlnPlot(object, features = c("CD8A","HLA-DRB1"), ncol=2,
        pt.size = 0.1, group.by = "seurat_clusters") & ylim(0,5) & stat_compare_means(comparisons = comparisons,symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), symbols = c("****", "***", "**", "*", "ns")), tip.length=0.01, step.increase=0.1) & theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) & theme(axis.line = element_line(color='black')) & theme(axis.text = element_text(colour = "black")) & theme(plot.title.position = 'plot',plot.title = element_text(hjust = 0.5))

#ANOVA stats for figure
vln <- VlnPlot(object, features = c("CD8A","HLA-DRB1"), ncol=2,
        pt.size = 0.1, group.by = "seurat_clusters") & ylim(0,5) & stat_compare_means(comparisons = comparisons,symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), symbols = c("****", "***", "**", "*", "ns")), tip.length=0.01, step.increase=0.1) & theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) & theme(axis.line = element_line(color='black')) & theme(axis.text = element_text(colour = "black")) & theme(plot.title.position = 'plot',plot.title = element_text(hjust = 0.5))

vlncd8a <- vln[[1]][["data"]]
vlnhladrb1<- vln[[2]][["data"]]

cd8a <- aov(CD8A ~ ident, data = vlncd8a) %>% tukey_hsd()
hladrb1 <- aov(`HLA-DRB1` ~ ident, data = vlnhladrb1) %>% tukey_hsd()

#try CD4 (3F WITH CD4)
# VlnPlot(object, features = c("CD8A","CD4"), ncol=2,
#         pt.size = 0.1, group.by = "seurat_clusters") & ylim(0,5) & stat_compare_means(comparisons = comparisons,symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), symbols = c("****", "***", "**", "*", "ns")), tip.length=0.01, step.increase=0.1) & theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) & theme(axis.line = element_line(color='black')) & theme(axis.text = element_text(colour = "black")) & theme(plot.title.position = 'plot',plot.title = element_text(hjust = 0.5))
# #ggsave("3G_withCD4.pdf", height=8, width=10)

##3G ----
#object <- readRDS("kcluster.rds")

all <- as.data.frame(table(object$seurat_clusters, object$time_point))
all <- subset(all, Freq > 0)

all$time_total <- all$Var2
all$time_total <- as.character(all$time_total)

all$time_total[grep("0", all$Var2)] <- "3"
all$time_total[grep("0.5", all$Var2)] <- "1"
all$time_total[grep("1", all$Var2)] <- "1"
all$time_total[grep("10", all$Var2)] <- "8"
all$time_total[grep("12", all$Var2)] <- "7"
all$time_total[grep("14", all$Var2)] <- "21"
all$time_total[grep("17", all$Var2)] <- "63"
all$time_total[grep("21", all$Var2)] <- "54"
all$time_total[grep("25", all$Var2)] <- "256"
all$time_total[grep("28", all$Var2)] <- "21"
all$time_total[grep("33", all$Var2)] <- "129"
all$time_total[grep("37", all$Var2)] <- "139"
all$time_total[grep("39", all$Var2)] <- "322"
all$time_total[grep("42", all$Var2)] <- "1045"
all$time_total[grep("49", all$Var2)] <- "749"
all$time_total[grep("56", all$Var2)] <- "3"
all$time_total[grep("59", all$Var2)] <- "11"
all$time_total[grep("61", all$Var2)] <- "3"
all$time_total[grep("-1", all$Var2)] <- "132"

all$Freq <- as.numeric(all$Freq)
all$time_total <- as.numeric(all$time_total)

all$total <- (((all$Freq)/(all$time_total))*100)

ggplot(all, aes(fill=Var1, y=total, x = Var2)) + geom_bar(position="stack",stat="identity") & theme_bw() & ggtitle("Activated T cells over time") & xlab("day") & ylab("Proportion of activated T cells") & scale_fill_discrete(name = "cluster")  & theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) & theme(axis.line = element_line(color='black')) & theme(axis.text = element_text(colour = "black")) & theme(plot.title.position = 'plot',plot.title = element_text(hjust = 0.5))
#ggsave("3G_barplot_proportion.pdf") 

##3H-----
library(SCPA)
library(msigdbr)
library(Seurat)
library(dplyr)
library(ggplot2)

#import genesets
pathways <- "C:/project/hallmark.csv"

objectk <- readRDS("kcluster.rds")

dneg1 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "-1")
d0 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "0")
d0.5 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "0.5")
d1 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "1")
d10 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "10")
d12 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "12")
d14 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "14")
d17 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "17")
d21 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "21")
d25 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "25")
d28 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "28")
d33 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "33")
d37 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "37")
d39 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "39")
d42 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "42")
d49 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "49")
d56 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "56")
d59 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "59")
d61 <- seurat_extract(objectk, meta1 = "time_point", value_meta1 = "61")

scpa_out.dneg1 <- compare_pathways(samples = list(dneg1,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d0 <- compare_pathways(samples = list(d0,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

#scpa_out.d0.5 <- compare_pathways(samples = list(d0.5,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

#scpa_out.d1 <- compare_pathways(samples = list(d1,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d10 <- compare_pathways(samples = list(d10,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d12 <- compare_pathways(samples = list(d12,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d14 <- compare_pathways(samples = list(d14,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d17 <- compare_pathways(samples = list(d17,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d21 <- compare_pathways(samples = list(d21,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d25 <- compare_pathways(samples = list(d25,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d28 <- compare_pathways(samples = list(d28,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d33 <- compare_pathways(samples = list(d33,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d37 <- compare_pathways(samples = list(d37,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d39 <- compare_pathways(samples = list(d39,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d42 <- compare_pathways(samples = list(d42,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d49 <- compare_pathways(samples = list(d49,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d56 <- compare_pathways(samples = list(d56,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d59 <- compare_pathways(samples = list(d59,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)

scpa_out.d61 <- compare_pathways(samples = list(d61,dneg1), pathways = pathways, downsample=7000, max_genes = 1000)


scpa_out.dneg1 <- scpa_out.dneg1 %>% mutate(dneg1_qval= qval)
scpa_out.d0 <- scpa_out.d0 %>% mutate(d0_qval= qval)
#scpa_out.d0.5 <- scpa_out.d0.5 %>% mutate(d0.5_qval= qval)
#scpa_out.d1 <- scpa_out.d1 %>% mutate(d1_qval= qval)
scpa_out.d10 <- scpa_out.d10 %>% mutate(d10_qval= qval)
scpa_out.d12 <- scpa_out.d12 %>% mutate(d12_qval= qval)
scpa_out.d14 <- scpa_out.d14 %>% mutate(d14_qval= qval)
scpa_out.d17 <- scpa_out.d17 %>% mutate(d17_qval= qval)
scpa_out.d21 <- scpa_out.d21 %>% mutate(d21_qval= qval)
scpa_out.d25 <- scpa_out.d25 %>% mutate(d25_qval= qval)
scpa_out.d28 <- scpa_out.d28 %>% mutate(d28_qval= qval)
scpa_out.d33 <- scpa_out.d33 %>% mutate(d33_qval= qval)
scpa_out.d37 <- scpa_out.d37 %>% mutate(d37_qval= qval)
scpa_out.d39 <- scpa_out.d39 %>% mutate(d39_qval= qval)
scpa_out.d42 <- scpa_out.d42 %>% mutate(d42_qval= qval)
scpa_out.d49 <- scpa_out.d49 %>% mutate(d49_qval= qval)
scpa_out.d56 <- scpa_out.d56 %>% mutate(d56_qval= qval)
scpa_out.d59 <- scpa_out.d59 %>% mutate(d59_qval= qval)
scpa_out.d61 <- scpa_out.d61 %>% mutate(d61_qval= qval)

scpa_out.6 <- merge(x = scpa_out.dneg1, y = c(scpa_out.d0,scpa_out.d10,scpa_out.d12, scpa_out.d14,scpa_out.d17,scpa_out.d21,scpa_out.d25,scpa_out.d28, scpa_out.d33,scpa_out.d37,scpa_out.d39,scpa_out.d42, scpa_out.d49,scpa_out.d56,scpa_out.d59,scpa_out.d61), by="Pathway")
scpa_out.7 <- scpa_out.6[,c("Pathway","dneg1_qval","d0_qval","d10_qval","d12_qval","d14_qval","d17_qval","d21_qval","d25_qval","d28_qval","d33_qval","d37_qval","d39_qval","d42_qval","d49_qval","d56_qval","d59_qval","d61_qval")]

d <- plot_heatmap(scpa_out.7,row_fontsize=8, column_fontsize=10,
                  column_names = c("-1", "0", "10","12", "14", "17", "21","25","28","33", "37", "39", "42","49","56","59", "61"),
                  cluster_columns = F,
                  show_row_names = T, scale_breaks=4)

#save heatmap
#pdf(file = "C:/project/4B.pdf")
# plot_heatmap(scpa_out.7,row_fontsize=8, column_fontsize=10,
#              column_names = c("-1", "0", "10","12", "14", "17", "21","25","28","33", "37", "39", "42","49","56","59", "61"),
#              cluster_columns = F,
#              show_row_names = T, scale_breaks=10)
#dev.off()

#Supplemental Figure 3 ----

##S3C ----
mergedObject.integrated.sct <- readRDS(file ="azimuth_mergedObject.integrated.sct.rds")

c03 <- subset(mergedObject.integrated.sct, orig.ident == "actCD4plusCD8" | (orig.ident == "CD3" & subject == "Pretransplant"))

Idents(c03) <- 'orig.ident'
DefaultAssay(c03) <- "RNA"
levels(c03)

c03.markers <- FindMarkers(c03, ident.1 = "actCD4plusCD8", ident.2 = "CD3", test.use = "t")
c03.markers.sig <- c03.markers[which(c03.markers$p_val_adj < 0.05),]

c03.markers.sig$genes <- rownames(c03.markers.sig)
c03_sig<- DoHeatmap(c03, features = c03.markers.sig$genes, slot='data') + scale_fill_gradientn(colors = c("white", "red")) + ggtitle("actCD4plusCD8_vs_CD3pretransplant_only_significant")
c03_sig & theme(text=element_text(size=8))

#only positive
c03.markers.sig.pos <- subset(c03.markers.sig, avg_log2FC >= 0)
#write.csv(c03.markers.sig, "actCD4plusCD8-CD3pretransplant_dge.csv")
#c03.markers.sig <- read.csv("actCD4plusCD8-CD3pretransplant_dge.csv")

#rerun clustering

#subset to only T cells
e.mergedObject.integrated.sct <- readRDS(file="C:/xeno/jn/PBMC_main_cell_types/pbmc.mergedObject.integrated.sct.azmiuth.rds")

e.tcell <- subset(e.mergedObject.integrated.sct, predicted.celltype.l1 == "CD4 T" | predicted.celltype.l1 == "CD8 T")

cd4t <- e.tcell

#rerun pca/umap only tcell - try to get more clusters
DefaultAssay(cd4t) <- "RNA"
#perform visualization and clustering steps 
#Normalize gene expression measurements for each cell by total expression and multiply this by scale factor 10000
object3 <- NormalizeData(cd4t, normalization.method = "LogNormalize", scale.factor = 10000)

#calculate the average expression and dispersion for each gene and place these into bins
#to calculate z-score for dispersion within each bin
object3 <- FindVariableFeatures(object3, mean.function = ExpMean, dispersion.function = LogVMR, mean.cutoff = c(0.1, 8), dispersion.cutoff = c(1, Inf), nfeatures = 5000)

#removing unwanted sources of variation (technical noise, batch effects, biological sources of variation (cell cycle stages_))
object3 <- ScaleData(object3, vars.to.regress = c("nCount_RNA", "percent.mito"))

#read in and subset to just positive genes output
c03.markers.sig <- read.csv("actCD4plusCD8-CD3pretransplant_dge.csv")
c03.markers.sig.pos <- subset(c03.markers.sig, avg_log2FC >= 0)
genes3 <- c03.markers.sig.pos$genes

object3 <- RunPCA(object3, features = genes3)

# Examine and visualize PCA results a few different ways
Idents(object3) <- "seurat_clusters"
DimPlot(object = object3, reduction = "pca")
DimHeatmap(object = object3, reduction = "pca", dims = 1:6, cells = 500, balanced = TRUE)
ElbowPlot(object3)

object3 <- FindNeighbors(object3, dims = 1:20) #adjust based on elbow plot
object3 <- FindClusters(object3, resolution = 0.8, verbose = FALSE)
object3 <- RunUMAP(object3, dims = 1:20) #adjust based on elbow plot

#saveRDS(object3,"kTcells.rds")
#object3 <- readRDS("kTcells.rds")

Idents(object3) <- "seurat_clusters"
object3.markers2 <- FindAllMarkers(object= object3)

object3.markers2 %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 10) %>%
  ungroup() -> top10log1c03
DoHeatmap(object3, features = top10log1c03$gene, size = 4) + theme(axis.text.y = element_text(size = 6)) + NoLegend()

object3.markers2 %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 10) %>%
  ungroup() -> top10log0c03
DoHeatmap(object3, features = top10log0c03$gene, size = 4) + theme(axis.text.y = element_text(size = 6)) + NoLegend()

object3.markers <- FindAllMarkers(object= object3, features = c("CD38","HLA-DRA","HLA-DRB1", "HLA-DRB5"))
#write.csv(object3.markers2, "kTcells_FindAllMarkers.csv")

#subset onto clusters that align with the geneset
object <- subset(object3, seurat_clusters == "0" | seurat_clusters  == "6" | seurat_clusters == "7" | seurat_clusters == "9")
table(object$seurat_clusters)

#saveRDS(object, "kcluster.rds")
#object <- readRDS("kcluster.rds")

##S3D ----
#object <- readRDS("kcluster.rds")
t1 <- subset(object, days == "-1" | days == "25" | days == "33" | days == "37" | days == "39" | days == "42"| days == "49")

p1 <- DimPlot(t1, label = F, group.by = "seurat_clusters", split.by="days") & theme(panel.border = element_rect(colour = "black", fill=NA, linewidth=0.25));p1  & theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) & ggtitle("Activated T cells over time") & theme(axis.line = element_line(linewidth = 0.25))#& theme(plot.margin = unit(c(1,1,1,1), "in"))
#ggsave("3F.pdf", width = 12, height = 3.5)

##S3E ----
#object <- readRDS("kcluster.rds")
object0 <- subset(object, seurat_clusters == "0")

comparisons <- list(c("0", "6"), c("0","7"), c("0","9"), c("6","7"),c("6","9"),c("7","9"))

library(ggpubr)

#top plot
DefaultAssay(object) <- "RNA"

#anova calculation
vln <- VlnPlot(object, features = c("IFNG"), split.by= "seurat_clusters", group.by = "seurat_clusters", split.plot=F, cols=c("red","blue","green","yellow")) + theme(legend.position = 'right') & ylim(0,5) & stat_compare_means(comparisons = comparisons,symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), symbols = c("****", "***", "**", "*", "ns"), step.increase=0.10))

vlnifng <- vln[[1]][["data"]]
ifng <- aov(IFNG ~ ident, data = vlnifng) %>% tukey_hsd()

#for figure
p1 <- VlnPlot(object, features = c("IFNG"), split.by= "seurat_clusters", group.by = "seurat_clusters", split.plot=F, cols=c("red","blue","green","yellow")) + theme(legend.position = 'right') & ylim(0,5) & stat_compare_means(comparisons = comparisons,symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), symbols = c("****", "***", "**", "*", "ns"), step.increase=0.10)) & theme(legend.position = 'none')
#ggsave("vln_cytokines_top.pdf", height = 6, width = 16)

#bottom plot

#find possible combinations for days
list1 <- c(-1,12,14,17,21,25,28,33,37,39,42,49,59,61)
list2 <- c(-1,12,14,17,21,25,28,33,37,39,42,49,59,61)
all_combinations <- expand.grid(list1=list1, list2=list2)
comparisons <- list(c("12","-1"),c("14","-1"),c("17","-1"),c("21","-1"),c("25","-1"),c("28","-1"),c("33","-1"),c("37","-1"),c("39","-1"),c("42","-1"),c("49","-1"),c("59","-1"),c("61","-1"),c("14","12"),c("17","12"),c("21","12"),c("25","12"),c("28","12"),c("33","12"),c("37","12"),c("39","12"),c("42","12"),c("49","12"),c("59","12"),c("61","12"),c("17","14"),c("21","14"),c("25","14"),c("28","14"),c("33","14"),c("37","14"),c("39","14"),c("42","14"),c("49","14"),c("59","14"),c("61","14"),c("21","17"),c("25","17"),c("28","17"),c("33","17"),c("37","17"),c("39","17"),c("42","17"),c("49","17"),c("59","17"),c("61","17"),c("25","21"),c("28","21"),c("33","21"),c("37","21"),c("39","21"),c("42","21"),c("49","21"),c("59","21"),c("61","21"),c("28","25"),c("33","25"),c("37","25"),c("39","25"),c("42","25"),c("49","25"),c("59","25"),c("61","25"),c("33","28"),c("37","28"),c("39","28"),c("42","28"),c("49","28"),c("59","28"),c("61","28"),c("37","33"),c("39","33"),c("42","33"),c("49","33"),c("59","33"),c("61","33"),c("39","37"),c("42","37"),c("49","37"),c("59","37"),c("61","37"),c("42","39"),c("49","39"),c("59","39"),c("61","39"),c("49","42"),c("59","42"),c("61","42"),c("59","49"),c("61","49"),c("61","59"))

vln2 <- VlnPlot(object0, features = c("IFNG"), group.by = "days") + theme(legend.position = 'right') & ylim(0,25)  & stat_compare_means(comparisons=comparisons,symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), symbols = c("****", "***", "**", "*", "ns"), step.increase=0.50))

vlnifng <- vln2[[1]][["data"]]

ifng <- aov(IFNG ~ ident, data = vlnifng) %>% tukey_hsd()

DefaultAssay(object0) <- "RNA"

p2 <- VlnPlot(object0, features = c("IFNG"), group.by = "days") + theme(legend.position = 'right') & ylim(-0.01,2.5) & theme(legend.position = 'none');p2

library(patchwork)
p1/ p2
#ggsave("3I.pdf", height = 10, width = 8)

##S3F ----
#object <- readRDS("kcluster.rds")

VlnPlot(object, features = c("CD38","HLA-DRA","TBX21","KLRD1"), ncol=2,
        pt.size = 0.1, group.by = "seurat_clusters") & ylim(0,5) & stat_compare_means(comparisons = comparisons,symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), symbols = c("****", "***", "**", "*", "ns")), tip.length=0.01, step.increase=0.11) & theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) & theme(axis.line = element_line(color='black')) & theme(axis.text = element_text(colour = "black")) & theme(plot.title.position = 'plot',plot.title = element_text(hjust = 0.5)) & xlab("Cluster")
#ggsave("3Gs.pdf", height=12, width=12)

#ANOVA calculations
vln <- VlnPlot(object, features = c("CD38","HLA-DRA","TBX21","KLRD1"), ncol=2,
        pt.size = 0.1, group.by = "seurat_clusters") & ylim(0,5) & stat_compare_means(comparisons = comparisons,symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), symbols = c("****", "***", "**", "*", "ns")), tip.length=0.01, step.increase=0.11) & theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) & theme(axis.line = element_line(color='black')) & theme(axis.text = element_text(colour = "black")) & theme(plot.title.position = 'plot',plot.title = element_text(hjust = 0.5)) & xlab("Cluster")

vlncd38 <- vln[[1]][["data"]]
vlnhladra <- vln[[2]][["data"]]
vlntbx21 <- vln[[3]][["data"]]
vlnklrd1 <- vln[[4]][["data"]]

cd38 <- aov(CD38 ~ ident, data = vlnifng) %>% tukey_hsd()
hladra <- aov(`HLA-DRA` ~ ident, data = vlnhladra) %>% tukey_hsd()
tbx21 <- aov(TBX21 ~ ident, data = vlntbx21) %>% tukey_hsd()
klrd1 <- aov(KLRD1 ~ ident, data = vlnklrd1) %>% tukey_hsd()

#ANOVA calculations for 3F and S3F

# vln <- VlnPlot(object, features = c("CD8A","CD38","HLA-DRA","HLA-DRB1","TBX21","KLRD1","CD4"),
#                pt.size = 0.1, group.by = "seurat_clusters") & ylim(0,20)& stat_compare_means(step.increase=0.35, comparisons=comparisons)
# 
# vlncd8a <- vln[[1]][["data"]]
# vlncd38 <- vln[[2]][["data"]]
# vlnhladra <- vln[[3]][["data"]]
# vlnhladrb1 <- vln[[4]][["data"]]
# vlntbx21 <- vln[[5]][["data"]]
# vlnklrd1 <- vln[[6]][["data"]]
# vlncd4 <- vln[[7]][["data"]]
# 
# cd8a <- aov(CD8A ~ ident, data = vlncd8a) %>% tukey_hsd()
# cd38 <- aov(CD38 ~ ident, data = vlncd38) %>% tukey_hsd()
# hladra <- aov(`HLA-DRA` ~ ident, data = vlnhladra) %>% tukey_hsd()
# hladrb1 <- aov(`HLA-DRB1` ~ ident, data = vlnhladrb1) %>% tukey_hsd()
# tbx21 <- aov(TBX21 ~ ident, data = vlntbx21) %>% tukey_hsd()
# klrd1 <- aov(KLRD1 ~ ident, data = vlnklrd1) %>% tukey_hsd()
# cd4.1 <- aov(CD4 ~ ident, data = vlncd4) %>% tukey_hsd()
# 
# cd8a$gene <- "CD8A"
# cd38$gene <- "CD38"
# hladra$gene <- "HLA-DRA"
# hladrb1$gene <- "HLA-DRB1"
# tbx21$gene <- "TBX21"
# klrd1$gene <- "KLRD1"
# cd4.1$gene <- "CD4"
# 
# stats <- rbind(cd8a, cd38, hladra, hladrb1, tbx21, klrd1, cd4.1)
# write.csv(stats, "3F_vln_anova_stats.csv")

##S3I-S3K----  
mergedObject.integrated.sct <- readRDS(file ="azimuth_mergedObject.integrated.sct.rds")

tfh <- subset(mergedObject.integrated.sct, orig.ident == "Tfh")

Idents(tfh) <- "seurat_clusters"

p2 <- DimPlot(tfh, group.by = "seurat_clusters",raster=F, label = TRUE, repel=T); p2 & theme(panel.border = element_rect(colour = "black", fill=NA, size=0.25))

cd4t <- tfh
DefaultAssay(cd4t) <- "RNA"
#perform visualization and clustering steps 
#Normalize gene expression measurements for each cell by total expression and multiply this by scale factor 10000
object <- NormalizeData(cd4t, normalization.method = "LogNormalize", scale.factor = 10000)

#calculate the average expression and dispersion for each gene and place these into bins
#to calculate z-score for dispersion within each bin
object <- FindVariableFeatures(object, mean.function = ExpMean, dispersion.function = LogVMR, mean.cutoff = c(0.1, 8), dispersion.cutoff = c(1, Inf))

#removing unwanted sources of variation (technical noise, batch effects, biological sources of variation (cell cycle stages_))
object <- ScaleData(object, vars.to.regress = c("nCount_RNA", "percent.mito"))

#perform linear dimensional reduction
object <- RunPCA(object, verbose = FALSE)

# Examine and visualize PCA results a few different ways
#DimPlot(object = object, reduction = "pca")
#DimHeatmap(object = object, reduction = "pca", dims = 1:6, cells = 500, balanced = TRUE)
ElbowPlot(object)

object <- FindNeighbors(object, dims = 1:9) #adjust based on elbow plot
object <- FindClusters(object, resolution = 0.6, verbose = FALSE)
object <- RunUMAP(object, dims = 1:9, min.dist=0.5, spread=1.0, seed.use=42) #adjust based on elbow plot

#S3I
my_cols2 <- c('0'='#648fff','1'='#f8b620','2'='#dc267f') 

s1 <- DimPlot(object, group.by = "seurat_clusters",label = F, shuffle=T,pt.size=1, cols=my_cols2); s1 + ggtitle("Tfh cells in blood")
#ggsave("tfh_umap_2.pdf", height= 3, width = 4)

table(object$seurat_clusters)

cd4t <- object
tfh <- cd4t

#saveRDS(tfh, "tfh_reclustered.rds")
#tfh <- readRDS("tfh_reclustered.rds")

#S3J
tfh$day <- tfh$subject
tfh$day <- as.character(tfh$day)
tfh$day[grep("Pretransplant", tfh$subject)] <- "0"
tfh$day[grep("D21", tfh$subject)] <- "21"
tfh$day[grep("D28", tfh$subject)] <- "28"
tfh$day[grep("D35", tfh$subject)] <- "35"
tfh$day[grep("D42", tfh$subject)] <- "42"
tfh$day[grep("D49", tfh$subject)] <- "49"

tfh$day <- as.factor(tfh$day)

all <- as.data.frame(table(tfh$seurat_clusters, tfh$day))

all <- subset(all, Freq > 0)

ggplot(all, aes(fill=Var1, y=Freq, x = Var2)) + geom_bar(position="stack",stat="identity")

all$time_total[grep("49", all$Var2)] <- "67"
all$time_total[grep("42", all$Var2)] <- "47"
all$time_total[grep("35", all$Var2)] <- "35"
all$time_total[grep("28", all$Var2)] <- "8"
all$time_total[grep("21", all$Var2)] <- "5"
all$time_total[grep("0", all$Var2)] <- "4"

all$Freq <- as.numeric(all$Freq)
all$time_total <- as.numeric(all$time_total)

all$total <- (((all$Freq)/(all$time_total))*100)

ggplot(all, aes(fill=Var1, y=total, x = Var2)) + geom_bar(position="stack",stat="identity")  + theme_bw() + ggtitle("Tfh cells in blood over time") + ylab("Proportion of activated T cells") + xlab("Day") + scale_fill_manual(values=c("#648fff","#f8b620","#dc267f"),name="Cluster") + theme(plot.title=element_text(hjust=0.5)) + theme(text = element_text(size = 14)) + theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) + theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) + theme(axis.text = element_text(colour = "black"))
#ggsave("tfh_barplot_2_proportion.pdf", height = 4, width = 6) 

#S3K 
DefaultAssay(tfh) <- "RNA"
my_cols2 <- c('0'='#648fff','1'='#f8b620','2'='#dc267f') 

#Add ANOVA stats 
comparisons <- list(c("0", "1"), c("0","2"), c("1","2"))

vln <- VlnPlot(tfh, features = c("ICOS","IL2RA","CD69","FAS","STAT3","CCR7","CXCR4","HLA-DRB1","HLA-DRB5"),
        pt.size = 0.1, group.by = "seurat_clusters", cols=my_cols2) & ylim(0,5) & stat_compare_means(comparisons = comparisons,symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), symbols = c("****", "***", "**", "*", "ns")), tip.length=0.01, step.increase=0.05) & theme(text = element_text(size = 10)) & theme(axis.text=element_text(size=10),axis.title=element_text(size=10)) & theme(plot.title = element_text(size = 10, face = "bold"),legend.title=element_text(size=10),legend.text=element_text(size=10)) & theme(axis.line = element_line(color='black')) & theme(axis.text = element_text(colour = "black")) & theme(plot.title.position = 'plot',plot.title = element_text(hjust = 0.5))

vlnicos <- vln[[1]][["data"]]
icos <- aov(ICOS ~ ident, data = vlnicos) %>% tukey_hsd()
icos$gene <- "ICOS"

vlnil2ra <- vln[[2]][["data"]]
il2ra <- aov(IL2RA ~ ident, data = vlnil2ra) %>% tukey_hsd()
il2ra$gene <- "IL2RA"

vlncd69 <- vln[[3]][["data"]]
cd69 <- aov(CD69 ~ ident, data = vlncd69) %>% tukey_hsd()
cd69$gene <- "CD69"

vlnfas <- vln[[4]][["data"]]
fas <- aov(FAS ~ ident, data = vlnfas) %>% tukey_hsd()
fas$gene <- "FAS"

vlnstat3 <- vln[[5]][["data"]]
stat3 <- aov(STAT3 ~ ident, data = vlnstat3) %>% tukey_hsd()
stat3$gene <- "STAT3"

vlnccr7 <- vln[[6]][["data"]]
ccr7 <- aov(CCR7 ~ ident, data = vlnccr7) %>% tukey_hsd()
ccr7$gene <- "CCR7"

vlncxcr4 <- vln[[7]][["data"]]
cxcr4 <- aov(CXCR4 ~ ident, data = vlncxcr4) %>% tukey_hsd()
cxcr4$gene <- "CXCR4"

vlndrb1 <- vln[[8]][["data"]]
drb1 <- aov(`HLA-DRB1` ~ ident, data = vlndrb1) %>% tukey_hsd()
drb1$gene <- "HLA-DRB1"

vlndrb5 <- vln[[9]][["data"]]
drb5 <- aov(`HLA-DRB5` ~ ident, data = vlndrb5) %>% tukey_hsd()
drb5$gene <- "HLA-DRB5"

VlnPlot(tfh, features = c("ICOS","IL2RA","CD69","FAS","STAT3","CCR7","CXCR4","HLA-DRB1","HLA-DRB5"), ncol=3,
        pt.size = 0.1, group.by = "seurat_clusters", cols=my_cols2) & ylim(0,6) & stat_compare_means(comparisons = comparisons,symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), symbols = c("****", "***", "**", "*", "ns")), tip.length=0.01, step.increase=0.1) & theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) & theme(axis.line = element_line(color='black')) & theme(axis.text = element_text(colour = "black")) & theme(plot.title.position = 'plot',plot.title = element_text(hjust = 0.5))
#ggsave("Supp3K_with_stats.pdf", height=12, width=16)

#save stats
stats <- rbind(icos, il2ra, cd69, fas, stat3, ccr7, cxcr4, drb1, drb5)
#write.csv(stats, "tfh_vln_anova.csv")

#Figure 4----

##4A ----
mergedObject.integrated.sct <- readRDS(file ="azimuth_mergedObject.integrated.sct.rds")

cd4cd8 <- subset(mergedObject.integrated.sct, orig.ident == "actCD4plusCD8")

setwd("C:/project/contig_annotations")
combined_TCR_1 <- readRDS(file = "combined_TCR_actCD4plusCD8.rds")

list.receptors.TCR <- c(combined_TCR_1)

combined.object.TCR <-combineExpression(list.receptors.TCR,
                                        cd4cd8,
                                        group.by="ID",
                                        cloneCall="strict",
                                        proportion=T)

combined.object.TCR <- subset(combined.object.TCR, CTgene != "NA")

#plot
compareClonotypes(combined.object.TCR, 
                  cloneCall="aa",
                  chain = "TRB",
                  split.by="subject",
                  graph = "alluvial",
                  exportTable=F) + ggtitle("All top clonotypes- TRB only") #+ theme(legend.position = "none")
setwd("C:/project")
#ggsave("4E_TRBonly_clonotypes_listed.pdf", height= 8, width = 6)

##4B ----
library(immunarch)

immdata <- repLoad("C:/project/immunarch-blood&kidney/test", .mode="single") 

tc <- trackClonotypes(immdata$data, c("CASSDGEVNTEAFF"), .col = "aa", .norm = T)
a<- vis(tc, .order = c("2_kidney33", "3_kidney45", "4_kidney61","1_hLNpreT","5_ipsihLN61","6_contrahLN61","D28filtered_contig_annotations","D35filtered_contig_annotations","D42filtered_contig_annotations","D49filtered_contig_annotations", .plot="line")) +ggtitle("CASSDGEVNTEAFF clonotype tracking across tissue types")+ theme(legend.position="none")+ scale_y_continuous(name= "Proportion", sec.axis=sec_axis(trans=~.*1000, name = "Total Number of Clonotypes"))

exp_vol <- repExplore(immdata$data, .method = "volume");vis(exp_vol)

exp_vol$Sample <- factor(exp_vol$Sample, levels = c("2_kidney33", "3_kidney45", "4_kidney61","1_hLNpreT","5_ipsihLN61","6_contrahLN61","D28filtered_contig_annotations","D35filtered_contig_annotations","D42filtered_contig_annotations","D49filtered_contig_annotations"))

exp_vol <- exp_vol[order(exp_vol$Sample),]

b <- ggplot(exp_vol, aes(x=Sample, y= Volume, group=1))+ geom_line(linetype="solid", color = "blue")+ geom_point(color="blue") + scale_y_continuous(position="right")

a | b

#save both and superimpose right line plot onto left bar plot
#ggsave("5D.pdf", height= 8, width = 12)

##4C ----
(setwd("C:/project"))

inputdata <- read_excel("turboGliph_input_data.xlsx", 
                        sheet = "all")
#no duplicates
inputdata_nodup <- distinct(inputdata, CDR3b, .keep_all=T)

set.seed(2)
res_gliph_combined_nd2 <- turboGliph::gliph_combined(cdr3_sequences = inputdata_nodup, n_cores=1)

plot_network(clustering_output = res_gliph_combined_nd2, color_info="ident.1", show_additional_columns = c("ident.1"),cluster_min_size=3)

y <- as.data.frame(res_gliph_combined_nd2[["cluster_properties"]])

#write.csv(y, "allgroups_turbogliph_clusters.csv")

##4L-4Q ----
setwd("C:/project")
mergedObject.integrated.sct <- readRDS(file ="azimuth_mergedObject.integrated.sct.rds")

cd4cd8 <- subset(mergedObject.integrated.sct, orig.ident == "actCD4plusCD8")

#must recluster cd4cd8
DefaultAssay(cd4cd8) <- "RNA"

#perform visualization and clustering steps 
#Normalize gene expression measurements for each cell by total expression and multiply this by scale factor 10000
cd4cd8 <- NormalizeData(cd4cd8, normalization.method = "LogNormalize", scale.factor = 10000)

#calculate the average expression and dispersion for each gene and place these into bins
#to calculate z-score for dispersion within each bin
cd4cd8 <- FindVariableFeatures(cd4cd8, mean.function = ExpMean, dispersion.function = LogVMR, mean.cutoff = c(0.1, 8), dispersion.cutoff = c(1, Inf), nfeatures = 5000)

#removing unwanted sources of variation (technical noise, batch effects, biological sources of variation (cell cycle stages_))
cd4cd8 <- ScaleData(cd4cd8, vars.to.regress = c("nCount_RNA", "percent.mito"))

#perform linear dimensional reduction
#object <- RunPCA(object, verbose = TRUE, ndims.print=1:50)
cd4cd8 <- RunPCA(cd4cd8)

# Examine and visualize PCA results a few different ways
Idents(cd4cd8) <- "seurat_clusters"
DimPlot(object = cd4cd8, reduction = "pca")
DimHeatmap(object = cd4cd8, reduction = "pca", dims = 1:6, cells = 500, balanced = TRUE)
ElbowPlot(cd4cd8)

cd4cd8 <- FindNeighbors(cd4cd8, dims = 1:20) #adjust based on elbow plot
cd4cd8 <- FindClusters(cd4cd8, resolution = 0.8, verbose = FALSE)
cd4cd8 <- RunUMAP(cd4cd8, dims = 1:20) #adjust based on elbow plot

p2 <- DimPlot(cd4cd8, group.by = "seurat_clusters",raster=F, label = TRUE, repel=T); p2 & theme(panel.border = element_rect(colour = "black", fill=NA, size=0.25))

p2 <- DimPlot(cd4cd8, group.by = "seurat_clusters", split.by = "subject", raster=F, label = F, repel=T); p2 & theme(panel.border = element_rect(colour = "black", fill=NA, size=0.25))

#pull in cd4cd8 tcrs
setwd("C:/project/contig_annotations")
combined_TCR_1 <- readRDS(file = "combined_TCR_actCD4plusCD8.rds")

list.receptors.TCR <- c(combined_TCR_1)

combined.object.TCR <-combineExpression(list.receptors.TCR,
                                        cd4cd8,
                                        group.by="ID",
                                        cloneCall="strict",
                                        proportion=T)

y <- combined.object.TCR@meta.data

#remove rows with no clonotype information
y <- subset(y, CTgene != "NA")

clonotype_timepoint <- as.data.frame(table(y$CTaa, y$subject))

y <- separate(y, col=CTaa, into=c("TRA","TRB"), sep= "_",remove=F)
y$barcode <- rownames(y)

#write.csv(y, "bloodclonotypesALLcd4cd8.csv")

combined.object.TCR@meta.data <- y

#kidney data
setwd("C:/project")
blood <- read_excel("allcd48cd8_overlapcomparisons.xlsx",sheet="blood")
kidney <- read_excel("allcd48cd8_overlapcomparisons.xlsx",sheet="kidney")
xeno <- read_excel("allcd48cd8_overlapcomparisons.xlsx",sheet="xeno")

blood_kidney <- merge(blood, kidney, by = "TRB")
blood_xeno <- merge(blood, xeno, by = "TRB")

#4M, 4P
#unique clonotypes in blood
blood_unique <- distinct(blood, TRB)
#unique clonotypes in kidney
kidney_unique <- distinct(kidney, TRB)
#unique clonotypes in known xeno-reactive clonotypes
xeno_unique <- distinct(blood, TRB)

#unique clonotypes overlapping in blood and kidney
blood_kidney_unique <- distinct(blood_kidney, CTaa)
#unique clonotypes overlapping in known xeno-reactive clonotypes and kidney
blood_xeno_unique <- distinct(blood_xeno, CTaa)

#4N
z <- merge(combined.object.TCR@meta.data, blood_kidney_unique, by ="CTaa")
cellname <- z$barcode

b <- DimPlot(combined.object.TCR, label=F, cells.highlight = cellname, cols.highlight = c("darkred"), cols= "pink", pt.size=3, sizes.highlight=3, split.by="subject") + ggtitle("TCRb clonotypes in blood overlap with kidney") + scale_color_manual(labels = c("blood only","kidney + blood"), values = c("pink", "darkred")) & theme(panel.border = element_rect(colour = "black", fill=NA, size=0.25));b
#ggsave("5F_kidney_umap_bytime.pdf")

#4Q
a <- merge(combined.object.TCR@meta.data, blood_xeno_unique, by ="CTaa")
cellname1 <- a$barcode

c <- DimPlot(combined.object.TCR, label=F, cells.highlight = cellname1, cols.highlight = c("darkred"), cols= "pink", pt.size=3, sizes.highlight=3, split.by="subject") + ggtitle("TCRb clonotypes in blood overlap with xeno-reactive clonotypes")+ scale_color_manual(labels = c("blood only","xeno-reactive clonotypes + blood"), values = c("pink", "darkred")) & theme(panel.border = element_rect(colour = "black", fill=NA, size=0.25));c

#library(gridExtra)
#bc <- grid.arrange(b, c, ncol=1); bc
#ggsave("5F_xdrtccs_umap_bytime.pdf")

#4L
b <- DimPlot(combined.object.TCR, label=F, cells.highlight = cellname, cols.highlight = c("darkred"), cols= "pink", pt.size=3, sizes.highlight=3) + ggtitle("TCRb clonotypes in blood overlap with kidney") + scale_color_manual(labels = c("blood only", "kidney + blood"), values = c("pink", "darkred"));b 
#ggsave("5F_kidney_umap_all.pdf")

#4O
c <- DimPlot(combined.object.TCR, label=F, cells.highlight = cellname1, cols.highlight = c("darkred"), cols= "pink", pt.size=3, sizes.highlight=3) + ggtitle("TCRb clonotypes in blood overlap with xeno-reactive clonotypes")+ scale_color_manual(labels = c("blood only","xeno-reactive clonotypes + blood"), values = c("pink", "darkred"));c 

b | c
#ggsave("5F_umap_all_2.pdf", height=6, width =14)
#ggsave("5F.pdf", height= 12,width=8)

#Supplemental Figure 4 ----

##S4A ----
library(immunarch)

immdata <- repLoad("C:/project/immunarch-blood&kidney/test", .mode="single") 

tc <- trackClonotypes(immdata$data, c("CASRIQGENTEAFF","CASSDGEVNTEAFF","CASSENGQPQHF","CASSHNTGELFF","CASSISSYNEQFF","CASSKSHLAGSYNEQFF","CASSSTGYSTDTQYF","CASSVTGTSGRYEQFF","CASTTFTGTSYSNEQFF","CSARDPASGTGNEQFF"), .col = "aa", .norm = T)
vis(tc, .order = c("2_kidney33", "3_kidney45", "4_kidney61","1_hLNpreT","5_ipsihLN61","6_contrahLN61","D28filtered_contig_annotations","D35filtered_contig_annotations","D42filtered_contig_annotations","D49filtered_contig_annotations", .plot="line")) & theme(text = element_text(size = 12)) & theme(axis.text=element_text(size=12),axis.title=element_text(size=12)) & theme(plot.title = element_text(size = 12),legend.title=element_text(size=12),legend.text=element_text(size=12)) & theme(axis.line = element_line(color='black')) & theme(axis.text = element_text(colour = "black")) & theme(plot.title.position = 'plot',plot.title = element_text(hjust = 0.35)) & theme(axis.text.x=element_text(angle = 0, vjust=1, hjust=1))
#ggsave("5Ds.pdf", height=6, width=10)
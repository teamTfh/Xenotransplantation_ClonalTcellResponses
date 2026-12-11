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
library(ggplot2)
library(patchwork)

sessionInfo()

#Figure 2 ----
##2K ----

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

##S2M-N ----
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

##S2M
y2 <- subset(y, tree == "137")

ggplot(data=y2, aes(x=time, y=DistanceFromGermline_mean, group=tree, color=tree)) + geom_line() + geom_point() + theme(legend.position="none")  + theme_classic() + ggtitle("Tree 137",subtitle="Tree 137") + xlab("day") + ylab("Number of mutations") +  theme(plot.title = element_text(hjust = 0.5)) + theme(plot.subtitle = element_text(hjust = 0.5)) + theme(axis.line = element_line(color='black'), plot.background = element_blank(), panel.grid.minor = element_blank(), panel.grid.major = element_blank()) + theme(axis.text = element_text(colour = "black")) + theme(legend.position="none") + theme(text = element_text(size = 14)) + theme(plot.subtitle = element_text(size = 18, face = "bold"))
#ggsave("tree137.pdf", height=4, width=6)

##S2N
y2 <- subset(y, tree == "2670")

ggplot(data=y2, aes(x=time, y=DistanceFromGermline_mean, group=tree, color=tree)) + geom_line() + geom_point() + theme(legend.position="none")  + theme_classic() + ggtitle("Tree 2670",subtitle="Tree 2670") + xlab("day") + ylab("Number of mutations") +  theme(plot.title = element_text(hjust = 0.5)) + theme(plot.subtitle = element_text(hjust = 0.5)) + theme(axis.line = element_line(color='black'), plot.background = element_blank(), panel.grid.minor = element_blank(), panel.grid.major = element_blank()) + theme(axis.text = element_text(colour = "black")) + scale_color_manual(values=c("#00A9FF")) + theme(legend.position="none") + theme(text = element_text(size = 14)) + theme(plot.subtitle = element_text(size = 18, face = "bold"))
#ggsave("tree2670.pdf", height = 4, width=6)

# ---- Supplemental Figure 2I-L: circulating B-cell RNA ----
bcell <- readRDS(path.expand("~/Downloads/bcell.rds"))
b_meta <- bcell@meta.data
b_cells <- rownames(b_meta)[b_meta$cell_type == "B cells" &
                              b_meta$scDblFinder.class == "singlet"]
genes <- c("BCL6", "ICOSLG", "CD40", "PRDM1", "MKI67")
b_expr <- t(as.matrix(GetAssayData(bcell, assay = "RNA", layer = "data")[genes, b_cells]))
b_data <- data.frame(cell = b_cells, day = as.numeric(as.character(b_meta[b_cells, "time_point"])),
                     subtype = b_meta[b_cells, "predicted.celltype.l2"], b_expr,
                     check.names = FALSE)
rm(bcell, b_expr)
stopifnot(nrow(b_data) == 2032L)

b_out <- Sys.getenv("BCELL_S2_OUTPUT_DIR", unset = path.expand("~/Downloads/S2I_L_Bcell_plots"))
dir.create(b_out, recursive = TRUE, showWarnings = FALSE)

# S2I-K: one violin per gene; exclude day -1 as in the manuscript.
b_time <- b_data[b_data$day != -1, ]
b_days <- sort(unique(b_time$day))
b_time$day_group <- factor(b_time$day, levels = b_days)
anchor_day <- c(-1, 10, 21, 25, 33, 37, 49, 59, 61)
anchor_rgb <- col2rgb(c("#DC9B93", "#C4A776", "#8FBB70", "#45B56D",
                        "#28B39B", "#22BDC2", "#94ABD1", "#B184B5", "#BA8CB1"))
day_rgb <- sapply(1:3, function(i) approx(anchor_day, anchor_rgb[i, ], xout = b_days, rule = 2)$y)
day_colours <- setNames(rgb(day_rgb[, 1], day_rgb[, 2], day_rgb[, 3],
                            maxColorValue = 255), as.character(b_days))

for (g in c("BCL6", "ICOSLG", "CD40")) {
  z <- data.frame(day = b_time$day, day_group = b_time$day_group,
                  expression = b_time[[g]])
  violin_days <- b_days[sapply(b_days, function(day) {
    v <- z$expression[z$day == day]
    length(v) >= 10 && length(unique(v)) > 1
  })]
  p <- ggplot(z, aes(day_group, expression, fill = day_group)) +
    geom_violin(data = z[z$day %in% violin_days, ], scale = "width", trim = TRUE,
                width = .88, colour = "black", linewidth = .35, alpha = .9, adjust = 1) +
    geom_point(position = position_jitter(width = .16, height = 0, seed = 20261116),
               colour = "black", size = .55, stroke = 0) +
    scale_fill_manual(values = day_colours, drop = FALSE) +
    scale_x_discrete(drop = FALSE, expand = expansion(add = .55)) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 5),
                       expand = expansion(mult = c(.025, .06))) +
    labs(x = "Day", y = bquote(italic(.(g)) ~ "expression level")) +
    theme_classic(base_size = 13, base_family = "Arial") +
    theme(legend.position = "none", axis.text = element_text(colour = "black", size = 13),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          axis.title = element_text(size = 15), axis.title.y = element_text(margin = margin(r = 8)),
          axis.title.x = element_text(margin = margin(t = 5)),
          axis.line = element_line(linewidth = .45), axis.ticks = element_line(linewidth = .35),
          axis.ticks.length = grid::unit(1.3, "mm"), plot.margin = margin(8, 10, 6, 6))
  panel <- c(BCL6 = "S2I", ICOSLG = "S2J", CD40 = "S2K")[[g]]
  quartz(file = file.path(b_out, paste0(panel, "_", g, ".pdf")), type = "pdf",
         width = 9.6, height = 4.4, family = "Arial", bg = "white")
  print(p)
  dev.off()
}

# S2L: PRDM1 and MKI67 across the four saved B-cell annotations, all days.
b_groups <- c("B naive", "B intermediate", "B memory", "Plasmablast")
b_data$group <- factor(b_data$subtype, levels = b_groups)
b_colours <- c("B naive" = "#6BAED6", "B intermediate" = "#67C39D",
               "B memory" = "#A78BC2", "Plasmablast" = "#F47A74")
b_labels <- c("B naive" = "Naive", "B intermediate" = "Intermediate",
              "B memory" = "Memory", "Plasmablast" = "Plasmablast")
plots <- lapply(c("PRDM1", "MKI67"), function(g) {
  z <- data.frame(group = b_data$group, expression = b_data[[g]])
  ggplot(z, aes(group, expression, fill = group)) +
    geom_violin(width = .95, scale = "width", trim = TRUE,
                colour = "#353535", linewidth = .45) +
    geom_point(position = position_jitter(width = .25, height = 0, seed = 20261116),
               size = .42, colour = "black", stroke = 0) +
    scale_fill_manual(values = b_colours) +
    scale_x_discrete(labels = b_labels, expand = expansion(add = .55)) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 4),
                       expand = expansion(mult = c(.025, .06))) +
    labs(x = NULL, y = bquote(italic(.(g)) ~ "expression level")) +
    theme_classic(base_size = 12, base_family = "Arial") +
    theme(legend.position = "none", axis.text = element_text(colour = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          axis.title.y = element_text(size = 13, margin = margin(r = 6)),
          axis.line = element_line(linewidth = .4), axis.ticks = element_line(linewidth = .4),
          plot.margin = margin(6, 7, 5, 4))
})
quartz(file = file.path(b_out, "S2L_PRDM1_MKI67.pdf"), type = "pdf",
       width = 7.2, height = 3.8, family = "Arial", bg = "white")
print(plots[[1]] + plots[[2]])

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
# Activated clusters 0, 6, 7, 9 versus naive T cells in unsorted PBMC 3' RNA.
# The original clustered T-cell object is saved here as keatingTcells.rds.
input_file <- path.expand("~/Downloads/keatingTcells.rds")
network_file <- "collectri_human_frozen.csv"
if (!file.exists(network_file))
  network_file <- path.expand("~/Documents/Xeno_manuscript/activated_TF_regulatory_analysis/resources/collectri_human_frozen.csv")
if (!file.exists(network_file)) stop("CollecTRI network CSV not found: ", network_file)
output_file <- "Figure3F_inferred_regulator_activity.pdf"

# decoupleR 2.9.7 was used for the manuscript figure.
local_library <- path.expand("~/Documents/Xeno_manuscript/activated_TF_regulatory_analysis/R_library")
if (dir.exists(local_library)) .libPaths(c(local_library, .libPaths()))
library(Matrix)
library(decoupleR)
library(limma)
library(ggplot2)
library(ggrepel)

object3 <- readRDS(input_file)
rna <- SeuratObject::LayerData(object3[["RNA"]], layer = "data")
m <- object3@meta.data
rm(object3)                               # Free memory after extracting the needed data.
invisible(gc())
m$cluster <- as.character(m$seurat_clusters)
m$sample <- as.character(m$sample_id)
m$day <- as.numeric(as.character(m$time_point))
singlet <- m$scDblFinder.class == "singlet"
activated <- singlet & m$cluster %in% c("0", "6", "7", "9")
naive <- singlet & m$cell_type2 == "T" &
  m$predicted.celltype.l2 %in% c("CD4 Naive", "CD8 Naive") &
  !m$cluster %in% c("0", "6", "7", "9")

# Keep genes detected in at least five cells from either comparison group.
genes <- rownames(rna)[Matrix::rowSums(rna[, activated | naive, drop = FALSE] > 0) >= 5]

network_file <- path.expand(
  "~/Documents/Xeno_manuscript/activated_TF_regulatory_analysis/resources/collectri_human_frozen.csv"
)
net <- read.csv(network_file)
net <- net[net$target %in% genes, ]
targets_per_TF <- tapply(net$target, net$source, function(x) length(unique(x)))
net <- net[net$source %in% names(targets_per_TF[targets_per_TF >= 10]), ]

# Average each group's saved RNA values within each blood sample.
profiles <- list()
profile_info <- list()
for (group in c("Activated", "Naive")) {
  gate <- if (group == "Activated") activated else naive
  for (sample in unique(m$sample)) {
    cells <- which(gate & m$sample == sample)
    if (length(cells) == 0) next
    name <- paste(group, sample, sep = "__")
    profiles[[name]] <- Matrix::rowMeans(rna[genes, cells, drop = FALSE])
    profile_info[[name]] <- data.frame(name, group, sample,
                                       day = unique(m$day[cells]), n_cells = length(cells))
  }
}
profile_info <- do.call(rbind, profile_info)
profile_matrix <- do.call(cbind, profiles)

# Infer activity from signed CollecTRI target-gene expression footprints.
activity <- decoupleR::run_ulm(mat = profile_matrix, network = net,
  .source = "source", .target = "target", .mor = "mor", minsize = 10,
  center = FALSE)
scores <- matrix(NA_real_, nrow = length(unique(activity$source)),
  ncol = ncol(profile_matrix),
  dimnames = list(sort(unique(activity$source)), colnames(profile_matrix)))
scores[cbind(match(activity$source, rownames(scores)),
             match(activity$condition, colnames(scores)))] <- activity$score

# Pair activated and naive groups from the same sample; require >=10 cells each.
a <- subset(profile_info, group == "Activated" & n_cells >= 10)
n <- subset(profile_info, group == "Naive" & n_cells >= 10)
paired_samples <- intersect(a$sample, n$sample)
paired_samples <- paired_samples[order(m$day[match(paired_samples, m$sample)])]
a <- a[match(paired_samples, a$sample), ]
n <- n[match(paired_samples, n$sample), ]
difference <- scores[, a$name, drop = FALSE] - scores[, n$name, drop = FALSE]
fit <- limma::eBayes(limma::lmFit(difference, matrix(1, ncol(difference), 1)))
results <- limma::topTable(fit, coef = 1, number = Inf, sort.by = "none")
results$TF <- rownames(results)
results$x <- results$logFC           # Mean paired activity difference, not log2 fold change.
results$y <- -log10(pmax(results$adj.P.Val, .Machine$double.xmin))

# Label the biologically-relevant panel used in the manuscript figure. The full list is in Supplemental Table 3.
panel <- c("TCF7", "LEF1", "FOXO1", "KLF2", "BACH2", "TBX21", "EOMES",
           "PRDM1", "RUNX3", "NFATC2", "AP1", "NFKB1", "REL", "RELA",
           "CIITA", "IRF4", "BATF", "STAT1", "STAT2", "IRF1", "IRF7", "IRF9")
labels <- results[results$TF %in% panel, ] # BACH2 lacks enough expressed targets.
labels$group <- ifelse(labels$adj.P.Val >= 0.05, "Not significant",
                       ifelse(labels$x > 0, "Activated-associated", "Naive-associated"))
colors <- c("Activated-associated" = "firebrick3",
            "Naive-associated" = "steelblue", "Not significant" = "#666666")

p3F <- ggplot(results, aes(x, y)) +
  geom_point(color = "grey80", alpha = .5, size = 1.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = .45) +
  geom_point(data = labels, aes(color = group), alpha = .85, size = 2.2) +
  geom_text_repel(data = labels, aes(label = TF, color = group), size = 3.5,
                  seed = 20261110, max.overlaps = Inf, force = 12,
                  max.iter = 20000, max.time = 3, box.padding = .48,
                  point.padding = .3, min.segment.length = 0,
                  segment.curvature = -.03, segment.ncp = 3,
                  segment.angle = 50, segment.alpha = .45) +
  scale_color_manual(values = colors) +
  scale_x_continuous(expand = expansion(mult = c(.12, .16))) +
  scale_y_continuous(expand = expansion(mult = c(.04, .1))) +
  theme_classic(base_size = 12, base_family = "Arial") +
  theme(legend.position = "none", plot.title = element_text(size = 15),
        plot.margin = margin(10, 18, 8, 8)) +
  labs(title = "Inferred transcriptional regulator activity",
       x = "Naive-associated  ←  Inferred activity difference  →  Activated-associated",
       y = expression(-log[10]("adjusted P")))

quartz(file = output_file, type = "pdf", width = 7.8, height = 6.1,
       family = "Arial", bg = "white")
print(p3F)
dev.off()
write.csv(results, "Figure3F_all_regulators.csv", row.names = FALSE)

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

##3H ----
                  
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

#try CD4 (3H WITH CD4)
# VlnPlot(object, features = c("CD8A","CD4"), ncol=2,
#         pt.size = 0.1, group.by = "seurat_clusters") & ylim(0,5) & stat_compare_means(comparisons = comparisons,symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf), symbols = c("****", "***", "**", "*", "ns")), tip.length=0.01, step.increase=0.1) & theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) & theme(axis.line = element_line(color='black')) & theme(axis.text = element_text(colour = "black")) & theme(plot.title.position = 'plot',plot.title = element_text(hjust = 0.5))
# #ggsave("3H_withCD4.pdf", height=8, width=10)

##3I-----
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
#pdf(file = "C:/project/3I.pdf")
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

##S3C ----
#object <- readRDS("kcluster.rds")
t1 <- subset(object, days == "-1" | days == "25" | days == "33" | days == "37" | days == "39" | days == "42"| days == "49")

p1 <- DimPlot(t1, label = F, group.by = "seurat_clusters", split.by="days") & theme(panel.border = element_rect(colour = "black", fill=NA, linewidth=0.25));p1  & theme(text = element_text(size = 14)) & theme(axis.text=element_text(size=14),axis.title=element_text(size=14)) & theme(plot.title = element_text(size = 14, face = "bold"),legend.title=element_text(size=14),legend.text=element_text(size=14)) & ggtitle("Activated T cells over time") & theme(axis.line = element_line(linewidth = 0.25))#& theme(plot.margin = unit(c(1,1,1,1), "in"))
#ggsave("3F.pdf", width = 12, height = 3.5)

##S3D ----
# `object` is the cluster 0/6/7/9 subset created above.
library(ggpubr)
library(patchwork)
DefaultAssay(object) <- "RNA"
s3 <- subset(object, cells = colnames(object)[object$scDblFinder.class == "singlet"])
s3$days <- factor(as.character(s3$days), levels = sort(unique(as.numeric(as.character(s3$days)))))
s3_0 <- subset(s3, seurat_clusters == "0")
# Test the saved RNA values, not the small display jitter added by VlnPlot().
d <- FetchData(s3, vars = c("IFNG", "IL32", "seurat_clusters", "days"), layer = "data")
stopifnot(nrow(d) == 2751)
dir.create("S3D_S3E_stats", showWarnings = FALSE)

cluster_cols <- c("#E0887C", "#95B755", "#6FC2C8", "#A98EC0")
day_cols <- c("#DC9B93", "#BAAA74", "#B0AE73", "#A2B372", "#8FBB70",
              "#45B56D", "#3AB47E", "#28B39B", "#22BDC2", "#35BAC4",
              "#51B5C8", "#94ABD1", "#B184B5", "#BA8CB1")

for (gene in c("IL32", "IFNG")) {
  p1 <- VlnPlot(s3, features = gene, group.by = "seurat_clusters",
                cols = cluster_cols, pt.size = .1)[[1]]
  v <- data.frame(ident = factor(d$seurat_clusters, levels = c("0", "6", "7", "9")),
                  value = d[[gene]])
  stats <- compare_means(value ~ ident, v, method = "wilcox.test",
                         p.adjust.method = "bonferroni")
  stats$p.adj <- pmin(1, 6 * stats$p)
  stats$stars <- as.character(cut(stats$p.adj, c(-Inf, 1e-4, 1e-3, 1e-2, .05, Inf),
                                  labels = c("****", "***", "**", "*", "ns")))
  stats$y.position <- 3 + .28 * (seq_len(nrow(stats)) - 1)
  p1 <- p1 + stat_pvalue_manual(stats, label = "stars", tip.length = .008,
                                inherit.aes = FALSE) + ylim(-.2, 5.2) +
    labs(title = gene, x = "Cluster", y = "Expression level") +
    theme(legend.position = "none", plot.title = element_text(hjust = .5))

  p2 <- VlnPlot(s3_0, features = gene, group.by = "days",
                cols = day_cols, pt.size = .1)[[1]]
  time <- data.frame(day = droplevels(d$days[d$seurat_clusters == "0"]),
                     value = d[[gene]][d$seurat_clusters == "0"])
  n <- table(time$day)
  days_tested <- names(n)[n >= 10]
  kw <- kruskal.test(value ~ day, subset(time, day %in% days_tested))$p.value
  time_pw <- compare_means(value ~ day, subset(time, day %in% days_tested),
                           method = "wilcox.test", p.adjust.method = "bonferroni")
  time_pw$p.adj <- pmin(1, nrow(time_pw) * time_pw$p)
  ymax <- 1.2 * max(time$value)
  p2 <- p2 + ylim(-.01, ymax) +
    annotate("text", x = length(n), y = .96 * ymax, hjust = 1, size = 3.2,
             label = paste0("Kruskal-Wallis P = ", formatC(kw, format = "e", digits = 2))) +
    labs(title = paste(gene, "expression in cluster 0 over time"),
         x = "Day", y = "Expression level") +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(hjust = .5))

  out <- file.path("S3D_S3E_stats", gene)
  write.csv(stats, paste0(out, "_cluster_stats.csv"), row.names = FALSE)
  write.csv(time_pw, paste0(out, "_time_posthoc.csv"), row.names = FALSE)
  write.csv(data.frame(day = names(n), cells = as.integer(n)),
            paste0(out, "_time_counts.csv"), row.names = FALSE)
  ggsave(paste0(out, "_clusters.pdf"), p1, width = 4.4, height = 4.53)
  ggsave(paste0(out, "_cluster0_over_time.pdf"), p2, width = 8, height = 4.2)
  top <- wrap_plots(plot_spacer(), p1, plot_spacer(), widths = c(1.8, 4.4, 1.8))
  ggsave(paste0(out, "_clusters_and_time.pdf"),
         wrap_plots(top, p2, ncol = 1, heights = c(4.53, 4.2)), width = 8, height = 8.73)
}

##S3E ----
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

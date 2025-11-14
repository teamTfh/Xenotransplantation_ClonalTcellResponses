#---- Combining the technical replicates together ----
#TCR beta and alpha chains were processed separately, but the code remains the same for both chains
samples <- c("01_hLNpreT", "05_kidney33", "06_kidney45", "07_kidney61", "09_ipsihLN61", "10_contrahLN61")

for (s in samples) {
  df1 <- read.delim(file.path(input_dir, paste0(sub("_", "_1_", s), ".tsv")), sep = "\t", fill = TRUE)
  df2 <- read.delim(file.path(input_dir, paste0(sub("_", "_2_", s), ".tsv")), sep = "\t", fill = TRUE)
  combined_df <- rbind(df1, df2)
  write.table(combined_df, file.path(output_dir, paste0(s, ".tsv")), sep = "\t", row.names = FALSE)
  print(paste("Combined file written for:", s))
}
----
#---- Loading Immunarch and combined TCR data ----
#install packages
install.packages("immunarch")
library(immunarch)
#Define the path to your input folder containing combined .tsv files and metadata.txt
file_path <- "/Users/ekaterinanovikova/TCRbeta/"
immdata <- repLoad(file_path)
#to set working directory
setwd("~/TCRbeta")
#Explore loaded data
View(immdata)
head(immdata)
#Read in tsv files into a list
datasets <- lapply(list.files(pattern = "\\.tsv$", recursive=T), data.table::fread)
datasets
----
# ---- Shannon entropy ----
#calculating shannon entropy 
exp_shannon_entropy <- repDiversity(immdata$data, .method = "hill", .q = 1)
print(exp_shannon_entropy)
shannon_exp_entropy_subset <- exp_shannon_entropy[1:6, ]
exp_shannon_values <- shannon_exp_entropy_subset$Value
print(exp_shannon_values)
shannon_entropy <- log(exp_shannon_values)
shannon_entropy
shannon_entropy_kidney <- shannon_entropy[2:4]
shannon_entropy_kidney
#shannon entropy for kidney timepoints, TCRbeta chains: 2.545597 5.640278 1.062175
# ---- Tracking clonotypes ----
#subset kidney samples
subset_data <- immdata$data[c("2_kidney33", "3_kidney45", "4_kidney61")]
#tracking the most abundant clonotypes K33 aa
tc1 <- trackClonotypes(subset_data, list(1, 10), .col = "aa")
t1 <- vis(tc1)
t1
#tracking the most abundant clonotypes K45 aa
tc2 <- trackClonotypes(subset_data, list(2, 11), .col = "aa")
t2 <- vis(tc2)
t2
#tracking the most abundant clonotypes K61 aa
tc3 <- trackClonotypes(subset_data, list(3, 10), .col = "aa")
t3 <- vis(tc3)
t3
#track the clonotype of interest
target <- c("CASSDGEVNTEAFF")
tc4 <- trackClonotypes(immdata$data, target, .col = "aa")
vis(tc4)
# ---- Overlap: morisita ----
imm_ov1 <- repOverlap(immdata$data, .method = "public", .verbose = F)
imm_ov2 <- repOverlap(immdata$data, .method = "morisita", .verbose = F)
p1 <- vis(imm_ov1)
p2 <- vis(imm_ov2, .text.size = 2)
p1 + p2
vis(imm_ov1, "heatmap2")
----
  
# ---- Circos plots ----
#Setup
install.packages("circlize")
install.packages("dplyr")
install.packages("stringr")
install.packages("readr")
suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
  library(immunarch)  # repOverlap, vis
  library(circlize)   # needed for vis(..., .plot = "circos")
})
# BLOOD: load & format
Blood <- read.csv(
  "/Users/ekaterinanovikova/Desktop/Ramin_Herati_lab/en9_iRepertoire/Blood/BLOOD_all_clonotypes.csv",
  check.names = FALSE
)
# Fix any NA or "" column names
bad_names <- which(is.na(names(Blood)) | names(Blood) == "")
names(Blood)[bad_names] <- paste0("V", bad_names)  
# Keep Sample + clonotype (token after first "_")
blood_df <- Blood %>%
  transmute(
    Timepoint  = Sample,
    CDR3.aa    = str_split_fixed(Clonotypes, "_", 2)[, 2]
  ) %>%
  mutate(
    Timepoint = str_replace_all(Timepoint, c(
      "D28" = "BloodDay28",
      "D35" = "BloodDay35",
      "D42" = "BloodDay42",
      "D49" = "BloodDay49"
    ))
  ) %>%
  filter(!is.na(CDR3.aa), CDR3.aa != "") %>%
  distinct(Timepoint, CDR3.aa, .keep_all = TRUE)
# KIDNEY + LN from immdata$data
# Make a long DF with sample name and CDR3.aa
combined_data <- bind_rows(
  lapply(names(immdata$data), function(nm) {
    df <- immdata$data[[nm]]
    if (!"CDR3.aa" %in% colnames(df)) return(NULL)
    tibble(Source = nm, CDR3.aa = df$CDR3.aa)
  })
)
stopifnot(nrow(combined_data) > 0)
# KIDNEY only (no LN)
kidney_only <- combined_data %>%
  filter(str_detect(Source, regex("kidney", ignore_case = TRUE))) %>%
  filter(!str_detect(Source, regex("LN|hLN", ignore_case = TRUE))) %>%
  mutate(
    Timepoint = case_when(
      Source == "2_kidney33" ~ "KidneyDay33",
      Source == "3_kidney45" ~ "KidneyDay45",
      Source == "4_kidney61" ~ "KidneyDay61",
      TRUE ~ Source
    )
  ) %>%
  filter(!is.na(CDR3.aa), CDR3.aa != "") %>%
  distinct(Timepoint, CDR3.aa, .keep_all = TRUE)
# LN only
ln_only <- combined_data %>%
  filter(str_detect(Source, regex("LN|hLN", ignore_case = TRUE))) %>%
  mutate(
    Timepoint = case_when(
      Source == "1_hLNpreT"     ~ "hLN_preTx",
      Source == "5_ipsihLN61"   ~ "IpsiLN61",
      Source == "6_contrahLN61" ~ "ContraLN61",
      TRUE ~ Source
    )
  ) %>%
  filter(!is.na(CDR3.aa), CDR3.aa != "") %>%
  distinct(Timepoint, CDR3.aa, .keep_all = TRUE)
#convert DF to immunarch-like list
make_rep_list <- function(df) {
  lst <- split(df, df$Timepoint)
  lapply(lst, function(x) x %>%
           select(CDR3.aa) %>%
           distinct())
}
#Build repertoires
# Kidney + Blood
reps_kidney_blood <- make_rep_list(bind_rows(
  kidney_only %>% select(Timepoint, CDR3.aa),
  blood_df    %>% select(Timepoint, CDR3.aa)
))
# Kidney + LN
reps_kidney_ln <- make_rep_list(bind_rows(
  kidney_only %>% select(Timepoint, CDR3.aa),
  ln_only     %>% select(Timepoint, CDR3.aa)
))
# sanity: no LN in kidney+blood set
stopifnot(!any(grepl("LN|hLN", names(reps_kidney_blood), ignore.case = TRUE)))
#Overlap matrices
ov_kidney_blood <- repOverlap(reps_kidney_blood, .method = "public")
ov_kidney_ln    <- repOverlap(reps_kidney_ln,    .method = "public")
# save overlap matrices
write_csv(as.data.frame(ov_kidney_blood), "overlap_matrix_kidney_blood.csv")
write_csv(as.data.frame(ov_kidney_ln),    "overlap_matrix_kidney_ln.csv")
#Circos plots
# A) Kidney + Blood
p_kidney_blood <- vis(ov_kidney_blood, .plot = "circos")
print(p_kidney_blood)
# B) Kidney + LN
p_kidney_ln <- vis(ov_kidney_ln, .plot = "circos")
print(p_kidney_ln)
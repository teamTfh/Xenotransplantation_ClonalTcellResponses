#set working directory
setwd("/Users/ekaterinanovikova/Desktop/earlytimepoints/samples")

#install packages
install.packages("immunarch")
library(readr)
library(dplyr)
library(immunarch)
library(readr)
library(purrr)
library(stringr)

#### reformating to airr ####
# Define paths
files <- list(
  Day5   = "/Users/ekaterinanovikova/Desktop/earlytimepoints/Day5_TRB.tsv",
  Day9   = "/Users/ekaterinanovikova/Desktop/earlytimepoints/Day9_TRB.tsv",
  Day15  = "/Users/ekaterinanovikova/Desktop/earlytimepoints/Day15_TRB.tsv",
  Day14L = "/Users/ekaterinanovikova/Desktop/earlytimepoints/Day14_lymphocele.csv"
)

# Read each file with the right delimiter
reps <- list(
  Day5   = read_tsv(files$Day5,   col_types = cols(.default = "c")),
  Day9   = read_tsv(files$Day9,   col_types = cols(.default = "c")),
  Day15  = read_tsv(files$Day15,  col_types = cols(.default = "c")),
  Day14L = read_delim(files$Day14L, delim = ";", col_types = cols(.default = "c"))
)

# Now reps is a named list of data frames, ready for immunarch
names(reps)

meta <- read_tsv("/Users/ekaterinanovikova/Desktop/earlytimepoints/metadata.txt",
                 col_types = cols(.default = "c"))

immdata1 <- list(data = reps, meta = meta)

View(immdata1)

#rename + clean the dataframe
normalize_to_immunarch <- function(df) {
  # Map MiXCR export names -> immunarch standard
  rename_map <- c(
    "readCount"         = "Clones",
    "readFraction"      = "Proportion",
    "aaSeqCDR3"         = "CDR3.aa",
    "allVHitsWithScore" = "V.name",
    "allJHitsWithScore" = "J.name",
    "refPoints"         = "Ref.points"
  )
  
  # Apply mapping if column exists
  for (src in names(rename_map)) {
    if (src %in% names(df) && !(rename_map[[src]] %in% names(df))) {
      names(df)[match(src, names(df))] <- rename_map[[src]]
    }
  }
  
  # Fallbacks
  if (!"Clones"    %in% names(df) && "readCount"    %in% names(df)) df <- rename(df, Clones = readCount)
  if (!"Proportion"%in% names(df) && "readFraction" %in% names(df)) df <- rename(df, Proportion = readFraction)
  if (!"CDR3.aa"   %in% names(df) && "aaSeqCDR3"    %in% names(df)) df <- rename(df, CDR3.aa = aaSeqCDR3)
  
  # Fix decimal commas in numeric-like columns
  if ("Clones" %in% names(df))     df$Clones     <- suppressWarnings(as.numeric(str_replace_all(df$Clones, ",", ".")))
  if ("Proportion" %in% names(df)) df$Proportion <- suppressWarnings(as.numeric(str_replace_all(df$Proportion, ",", ".")))
  
  # Reorder important columns to front
  needed <- c("Clones","Proportion","CDR3.aa","V.name","J.name")
  df %>% relocate(any_of(needed))
}

# Apply to all samples in immdata1$data
immdata1$data <- imap(immdata1$data, ~ normalize_to_immunarch(.x))

# Check result
lapply(immdata1$data, names)

#### clonotypes tracking ####

View(immdata1)


# Now track clonotypes; use .col = "aa" which expects the column named "CDR3"
tc1 <- trackClonotypes(immdata1$data, list(1, 15), .col = "aa")
tc1
View(tc1)
p2 <- vis(tc1)
p2

#day 9 blood and other timepoints
tc2 <- trackClonotypes(immdata1$data, list(2, 52), .col = "aa")
tc2
View(tc2)
write.csv(tc2, file = "tc2.csv", row.names = FALSE)
p3 <- vis(tc2)
p3

#day 9 blood and other timepoints, top15
tc3 <- trackClonotypes(immdata1$data, list(2, 15), .col = "aa")
tc3
p0 <- vis(tc3)
p0

#day 15 blood and other timepoints
tc4 <- trackClonotypes(immdata1$data, list(3, 152), .col = "aa")
tc4
View(tc4)
write.csv(tc4, file = "Day15_pverlaps.csv", row.names = FALSE)
p4 <- vis(tc4)
p4


#day 15 blood and other timepoints
tc5 <- trackClonotypes(immdata1$data, list(3, 15), .col = "aa")
tc5
View(tc5)

p5 <- vis(tc5)
p5

#lymphocele Day 14 and other timepoints
tc6 <- trackClonotypes(immdata1$data, list(4, 30), .col = "aa")
tc6
View(tc6)
write.csv(tc6, file = "Lymphocele14_overlaps.csv", row.names = FALSE)

p6 <- vis(tc6)
p6

# filter: keep rows where Day5, Day9, and Day15 are all > 0
tc6_filtered <- tc6 %>%
  filter(Day9 > 0 | Day15 > 0)

# check result
View(tc6_filtered)
write.csv(tc6_filtered, file = "Lymphocele14_Non0overlaps.csv", row.names = FALSE)
#0.04623415, sum of all overlaping clonotypes, % of repertoire in Lymphocele Day 14
sum(tc6_filtered$Day14L, na.rm = TRUE)
View(immdata)

exp_len <- repExplore(immdata$data, .method = "len", .col = "aa")
p1 <- vis(exp_len)
p1

exp_vol <- repExplore(immdata$data, .method = "volume")
p <- vis(exp_vol)
p

df <- read_delim(
  "/Users/ekaterinanovikova/Desktop/earlytimepoints/POD14L_TCR_with_frequency_1.csv",
  delim = ";",
  col_types = cols(.default = "c")
)

View(df)

row_xeno <- df[,"Xeno"]
View(row_xeno)

# Count how many wells in that row are exactly "XDRTCC" 
#70
count_xdrtcc <- sum(row_xeno == "XDRTCC", na.rm = TRUE)

count_xdrtcc




#### Decided not to include lymphocele data, because it's prior to cell proliferation -> the interpretation is limited.####
#### you can skip this part if the data is in airr ####
# Define paths
files <- list(
  Day5   = "/Users/ekaterinanovikova/Desktop/earlytimepoints/samples/Day5_TRB.tsv",
  Day9   = "/Users/ekaterinanovikova/Desktop/earlytimepoints/samples/Day9_TRB.tsv",
  Day15  = "/Users/ekaterinanovikova/Desktop/earlytimepoints/samples/Day15_TRB.tsv"
)

# Read each file with the right delimiter
reps <- list(
  Day5   = read_tsv(files$Day5,   col_types = cols(.default = "c")),
  Day9   = read_tsv(files$Day9,   col_types = cols(.default = "c")),
  Day15  = read_tsv(files$Day15,  col_types = cols(.default = "c"))
)

# Now reps is a named list of data frames, ready for immunarch
names(reps)

meta <- read_tsv("/Users/ekaterinanovikova/Desktop/earlytimepoints/samples/metadata.txt",
                 col_types = cols(.default = "c"))

immdata1 <- list(data = reps, meta = meta)

View(immdata1)

# Function to rename + clean one dataframe
normalize_to_immunarch <- function(df) {
  # Map MiXCR export names -> immunarch standard
  rename_map <- c(
    "readCount"         = "Clones",
    "readFraction"      = "Proportion",
    "aaSeqCDR3"         = "CDR3.aa",
    "allVHitsWithScore" = "V.name",
    "allJHitsWithScore" = "J.name",
    "refPoints"         = "Ref.points"
  )
  
  # Apply mapping if column exists
  for (src in names(rename_map)) {
    if (src %in% names(df) && !(rename_map[[src]] %in% names(df))) {
      names(df)[match(src, names(df))] <- rename_map[[src]]
    }
  }
  
  # Fallbacks
  if (!"Clones"    %in% names(df) && "readCount"    %in% names(df)) df <- rename(df, Clones = readCount)
  if (!"Proportion"%in% names(df) && "readFraction" %in% names(df)) df <- rename(df, Proportion = readFraction)
  if (!"CDR3.aa"   %in% names(df) && "aaSeqCDR3"    %in% names(df)) df <- rename(df, CDR3.aa = aaSeqCDR3)
  
  # Fix decimal commas in numeric-like columns
  if ("Clones" %in% names(df))     df$Clones     <- suppressWarnings(as.numeric(str_replace_all(df$Clones, ",", ".")))
  if ("Proportion" %in% names(df)) df$Proportion <- suppressWarnings(as.numeric(str_replace_all(df$Proportion, ",", ".")))
  
  # Reorder important columns to front
  needed <- c("Clones","Proportion","CDR3.aa","V.name","J.name")
  df %>% relocate(any_of(needed))
}

# Apply to all samples in immdata1$data
immdata1$data <- imap(immdata1$data, ~ normalize_to_immunarch(.x))

# Check result
lapply(immdata1$data, names)

#### clonotypes tracking ####

View(immdata1)


target1 <- c("CASSDGEVNTEAFF")
tc6 <- trackClonotypes(immdata1$data, target1, .col = "aa")
p6 <- vis(tc6, .plot = "smooth")
fixVis(p6)

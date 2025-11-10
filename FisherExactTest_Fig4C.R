#### FISHER EXACT TEST b/w LNs and Kidney ####
#Kidney Day 33 and Kidney Day 45, p-value = 0.0001301
fisher.test( matrix(data = c(1, 481, 26, 1e8), nrow=2))
#Kidney Day 33 and Kidney Day 61, p-value = 1
fisher.test( matrix(data = c(0, 27, 6, 1e8), nrow=2))
#Kidney Day 45 and Kidney Day 61, p-value = 2.892e-05
fisher.test( matrix(data = c(1, 5, 481, 1e8), nrow=2))
#Kidney Day 45 and ContraLN Day 61, p-value = 1.079e-07
fisher.test( matrix(data = c(2, 95, 480, 1e8), nrow=2))
#Kidney Day 45 and IpsiLN Day 61, p-value = 2.05e-12
fisher.test( matrix(data = c(3, 46, 479, 1e8), nrow=2))
#Kidney Day 61 and ContraLN Day 61, p-value = 5.82e-06
fisher.test( matrix(data = c(1, 96, 5, 1e8), nrow=2))
#Kidney Day 61 and IpsiLN Day 61, p-value = 2.94e-06
fisher.test( matrix(data = c(1, 48, 5, 1e8), nrow=2))
#ContraLN Day 61 and IpsiLN Day 61, p-value = 1.63e-14
fisher.test( matrix(data = c(3, 46, 94, 1e8), nrow=2))
value = -log10(1)
value

# Load necessary libraries
library(tidyverse)
library(reshape2)
library(viridis)
library(ggplot2)

# Define your labels
labels <- c(
  "Kidney Day 33",
  "Kidney Day 45",
  "Kidney Day 61",
  "Contralateral Iliac LN Day 61",
  "Ipsilateral Iliac LN Day 61"
)

# Create the matrix
data_matrix <- matrix(c(
  NA,      3.886,  0,      0,      0,
  3.885723, NA,    4.539,  6.967,  11.688,
  0,       4.539,  NA,     5.235,  5.532,
  0,       6.967,  5.235,  NA,     13.788,
  0,       11.688, 5.532,  13.788, NA
), nrow = 5, byrow = TRUE)

# Assign row and column names
rownames(data_matrix) <- labels
colnames(data_matrix) <- labels

# Melt into long format
data_long <- melt(data_matrix, na.rm = FALSE)

# Plot the heatmap with reversed y-axis
ggplot(data_long, aes(x = Var2, y = Var1, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_viridis(option = "viridis", na.value = "white", name = "-log(p)") +
  scale_y_discrete(limits = rev(labels)) +  # Reverse the y-axis order
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(x = "", y = "", title = "Heatmap of -log(p value)")

#### FISHER EXACT TEST b/w Blood and Kidney ####
#Kidney Day 33 and Blood 28, p-value = 1
fisher.test( matrix(data = c(0, 16, 27, 1e8), nrow=2))
#Kidney Day 45 and Blood 28, p-value = 7.712e-05
fisher.test( matrix(data = c(1, 15, 481, 1e8), nrow=2))
#Kidney Day 61 and Blood 28, p-value = 9.6e-07
fisher.test( matrix(data = c(1, 15, 5, 1e8), nrow=2))
#Kidney Day 33 and Blood 35, p-value = 9.99e-06
fisher.test( matrix(data = c(1, 36, 26, 1e8), nrow=2))
#Kidney Day 45 and Blood 35, p-value < 2.2e-16
fisher.test( matrix(data = c(11, 26, 471, 1e8), nrow=2))
res2 <- fisher.test(matrix(c(11, 26, 471, 1e8), nrow = 2))
format(res2$p.value, scientific = TRUE, digits = 22)
#Kidney Day 45 and Blood 42, p-value < 2.2e-16
fisher.test( matrix(data = c(7, 30, 475, 1e8), nrow=2))
res3 <- fisher.test(matrix(c(7, 30, 475, 1e8), nrow = 2))
format(res3$p.value, scientific = TRUE, digits = 22)
#Kidney Day 61 and Blood 35, p-value = 2.22e-06
fisher.test( matrix(data = c(1, 36, 5, 1e8), nrow=2))
#Kidney Day 33 and Blood 42, p-value = 5.67e-06
fisher.test( matrix(data = c(1, 20, 26, 1e8), nrow=2))
#Kidney Day 33 and Blood 49, p-value = 8.91e-06
fisher.test( matrix(data = c(1, 32, 26, 1e8), nrow=2))
#Kidney Day 45 and Blood 49, p-value = 5.022813313920249264714e-41
fisher.test( matrix(data = c(9, 24, 473, 1e8), nrow=2))
res <- fisher.test(matrix(c(9, 24, 473, 1e8), nrow = 2))
format(res$p.value, scientific = TRUE, digits = 22)
#Blood Day 28 and Ipsilateral LN, p-value = 4e-06, -log = 5.398
fisher.test( matrix(data = c(1, 24, 15, 1e8), nrow=2))
#Blood Day 49 and Contralateral LN, p-value = 3.298e-05, -log = 4.482
fisher.test( matrix(data = c(1, 96, 33, 1e8), nrow=2))

#Blood Day 28 and Blood 35, p-value = 2.610707507739059840721e-17
fisher.test( matrix(data = c(3, 13, 34, 1e8), nrow=2))
res4 <- fisher.test(matrix(c(3, 13, 34, 1e8), nrow = 2))
format(res4$p.value, scientific = TRUE, digits = 22)

#Blood Day 28 and Blood 42, p-value 
fisher.test( matrix(data = c(3, 13, 18, 1e8), nrow=2))
res5 <- fisher.test(matrix(c(3, 13, 18, 1e8), nrow = 2))
format(res5$p.value, scientific = TRUE, digits = 22)

#Blood Day 28 and Blood 49, p-value 
res6 <- fisher.test(matrix(c(3, 13, 30, 1e8), nrow = 2))
format(res6$p.value, scientific = TRUE, digits = 22)

#Blood Day 35 and Blood 42, p-value 
res7 <- fisher.test(matrix(c(10, 27, 11, 1e8), nrow = 2))
format(res7$p.value, scientific = TRUE, digits = 22)

#Blood Day 35 and Blood 49, p-value 3.148409142864038448456e-70
res8 <- fisher.test(matrix(c(12, 25, 21, 1e8), nrow = 2))
format(res8$p.value, scientific = TRUE, digits = 22)

#Blood Day 42 and Blood 49, p-value 
res9 <- fisher.test(matrix(c(9, 12, 24, 1e8), nrow = 2))
format(res9$p.value, scientific = TRUE, digits = 22)


# Define labels in your desired order (Kidney first, then Blood)
labels2 <- c(
  "Kidney Day 33",
  "Kidney Day 45",
  "Kidney Day 61",
  "Blood Day 28",
  "Blood Day 35",
  "Blood Day 42",
  "Blood Day 49",
  "Ipsilateral LN Day 61",
  "Contralateral LN Day 61"
)

# Create the matrix from your data
data_matrix2 <- matrix(c(
  NA,      3.886,     0,         0,         0,         5.24641,     5.05012229596,
  3.885723, NA,       4.539,     4.11283297911, 0,     30.2251012692, 40.2990529632,
  0,       4.539,     NA,        0,         5.65364702555, 0,       0,
  0,       4.1128,    0,         NA,       16.5832417819, 17.3498102738, 16.7367882176,
  5.0,     49.6045134682, 5.65364702555, 16.5832417819, NA, 58.8398806429, 69.5019088351,
  5.24641, 30.2251012692, 0,     17.3498102738, 58.8398806429, NA, 53.3857787968,
  5.05012229596, 40.2990529632, 0, 16.7367882176, 69.5019088351, 53.3857787968, NA
), nrow = 7, byrow = TRUE)

# Assign row and column names
rownames(data_matrix2) <- labels2
colnames(data_matrix2) <- labels2

# Convert to long format
data_long2 <- melt(data_matrix2, na.rm = FALSE)

# Generate heatmap
ggplot(data_long2, aes(x = Var2, y = Var1, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_viridis(option = "viridis", na.value = "white", name = "-log(p)") +
  scale_y_discrete(limits = rev(labels2)) +  # Reverse y-axis for top-to-bottom order
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(x = "", y = "", title = "Heatmap of -log(p value) between Kidney and Blood")

#### FISHER EXACT TEST for figures 4K and 4N ####
#kidney and blood overlap

res10 <- fisher.test(matrix(c(173, 644, 70, 1e8), nrow = 2))
format(res10$p.value, scientific = TRUE, digits = 22)
res10$p.value < .Machine$double.eps 

#XDRTCC and blood overlap

res11 <- fisher.test(matrix(c(140, 1442, 70, 1e8), nrow = 2))
format(res11$p.value, scientific = TRUE, digits = 22)


# Build a 9x9 matrix (Kidney, Blood, LN) and plot a heatmap

library(reshape2)
library(ggplot2)
library(viridis)

# ---- Final label order ----
labels2 <- c(
  "Kidney Day 33",
  "Kidney Day 45",
  "Kidney Day 61",
  "Blood Day 28",
  "Blood Day 35",
  "Blood Day 42",
  "Blood Day 49",
  "Ipsilateral LN Day 61",
  "Contralateral LN Day 61"
)

# ---- Initialize 9x9 with zeros and NA on diagonal ----
mat <- matrix(0, nrow = 9, ncol = 9, dimnames = list(labels2, labels2))
diag(mat) <- NA

# ---- Fill Kidney–Blood/Blood–Kidney (from your original 7x7 block) ----
kb_vals <- matrix(c(
  NA,      3.886,     0,         0,         0,         5.24641,     5.05012229596,
  3.885723, NA,       4.539,     4.11283297911, 0,     30.2251012692, 40.2990529632,
  0,       4.539,     NA,        0,         5.65364702555, 0,       0,
  0,       4.1128,    0,         NA,       16.5832417819, 17.3498102738, 16.7367882176,
  5.0,     49.6045134682, 5.65364702555, 16.5832417819, NA, 58.8398806429, 69.5019088351,
  5.24641, 30.2251012692, 0,     17.3498102738, 58.8398806429, NA, 53.3857787968,
  5.05012229596, 40.2990529632, 0, 16.7367882176, 69.5019088351, 53.3857787968, NA
), nrow = 7, byrow = TRUE)

kb_labels <- labels2[1:7]
rownames(kb_vals) <- kb_labels
colnames(kb_vals) <- kb_labels
mat[kb_labels, kb_labels] <- kb_vals

# ---- Fill Kidney–LN and LN–LN (from your 5x5 Kidney–LN block) ----
# Provided 5x5 uses “Contralateral/Ipsilateral Iliac LN Day 61” -> map to final labels
kid_ln_input_labels <- c(
  "Kidney Day 33",
  "Kidney Day 45",
  "Kidney Day 61",
  "Contralateral Iliac LN Day 61",
  "Ipsilateral Iliac LN Day 61"
)

kid_ln_vals <- matrix(c(
  NA,      3.886,  0,      0,      0,
  3.885723, NA,    4.539,  6.967,  11.688,
  0,       4.539,  NA,     5.235,  5.532,
  0,       6.967,  5.235,  NA,     13.788,
  0,       11.688, 5.532,  13.788, NA
), nrow = 5, byrow = TRUE)
rownames(kid_ln_vals) <- kid_ln_input_labels
colnames(kid_ln_vals) <- kid_ln_input_labels

map_ln <- c(
  "Contralateral Iliac LN Day 61" = "Contralateral LN Day 61",
  "Ipsilateral Iliac LN Day 61"   = "Ipsilateral LN Day 61"
)

kidneys <- c("Kidney Day 33","Kidney Day 45","Kidney Day 61")
ln_in  <- names(map_ln)
ln_out <- unname(map_ln)

# Kidney vs LN
for (k in kidneys) {
  for (j in seq_along(ln_in)) {
    v <- kid_ln_vals[k, ln_in[j]]
    mat[k, ln_out[j]] <- v
    mat[ln_out[j], k] <- v
  }
}
# LN vs LN
for (i in seq_along(ln_in)) {
  for (j in seq_along(ln_in)) {
    v <- kid_ln_vals[ln_in[i], ln_in[j]]
    mat[ln_out[i], ln_out[j]] <- v
  }
}

# ---- Blood–LN specified values (others remain 0) ----
# Blood Day 28 ↔ Ipsilateral LN: 5.398
mat["Blood Day 28", "Ipsilateral LN Day 61"] <- 5.398
mat["Ipsilateral LN Day 61", "Blood Day 28"] <- 5.398

# Blood Day 49 ↔ Contralateral LN: 4.482
mat["Blood Day 49", "Contralateral LN Day 61"] <- 4.482
mat["Contralateral LN Day 61", "Blood Day 49"] <- 4.482

# ---- Heatmap ----
data_long <- melt(mat, na.rm = FALSE)
ggplot(data_long, aes(x = Var2, y = Var1, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_viridis(option = "viridis", na.value = "white", name = "-log(p)") +
  scale_y_discrete(limits = rev(labels2)) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(x = "", y = "", title = "Heatmap of -log(p value) between Kidney, Blood, and LN")
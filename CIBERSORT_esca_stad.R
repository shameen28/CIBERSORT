## With raw counts of ESCA-STAD TCGA RNA-Seq, CIBERSORT input file created, plots generated from CIBERSORT output files,
# Correlation plots created for MSI-H; network plots created for significantly correlated immune cell pairs( adj p(q) < 0.05, r > 0.4)
library(readr)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(scales)
library(tidyr)
library(biomaRt)
# Load the raw counts 
upGI_raw_counts <- read_csv("~/Downloads/Objective_2/ESCA_STAD/ESCA_STAD_RNA_seq_raw_counts.csv") # 60660,475 # Created in esca_stad_DEGs.R
# Convert first column as rownames
upGI_raw_counts <- column_to_rownames(upGI_raw_counts, var = "...1")
# Transpose
upGI_raw_counts <- as.data.frame(t(upGI_raw_counts))
# Convert the Ensembl ID version to Ensembl ID 
upGI_raw_counts$ensemble_id <- gsub("\\..*", "", rownames(upGI_raw_counts)) # Remove everything after the dot (".") to keep only Ensembl Gene ID & store it in ensemble_id
# Reorder the columns
upGI_raw_counts <- upGI_raw_counts[,c(ncol(upGI_raw_counts), 1:(ncol(upGI_raw_counts) - 1))]
# Use biomart to fetch gene info
ensembl_con <- useEnsembl("ensembl", dataset = 'hsapiens_gene_ensembl', mirror ="us")
# Get start and end positions to calculate gene length
# Input info is Ensembl_ID
gene_lengths <- getBM(
  attributes = c("start_position", "end_position", "ensembl_gene_id_version","ensembl_gene_id"),
  filters = "ensembl_gene_id", # Filter name as in biomart
  values = upGI_raw_counts$ensemble_id, # Filter name as in our dataset
  mart = ensembl_con
) 
# Compute length (bp) for each row
gene_lengths$gene_length <- with(gene_lengths,
                                 end_position - start_position + 1
)
# Build a named vector of lengths, keyed by the ID
lengths <- gene_lengths$gene_length
names(lengths) <- gene_lengths$ensembl_gene_id
length(lengths) # 59359 genes whose gene lengths are known
upGI_raw_counts <- rownames_to_column(upGI_raw_counts, var = "ensembl_id_version")

# cibersort_expr <- column_to_rownames(upGI_raw_counts, var = "ensemble_id")
# error--- duplicate 'row.names' are not allowed
# ------------------------------------------------------ #
# find duplicated IDs (Exploratory)
dup_samples <- upGI_raw_counts$ensemble_id[duplicated(upGI_raw_counts$ensemble_id)]
# retrieves all rows for those duplicated IDs
dup_samples_df <- upGI_raw_counts[upGI_raw_counts$ensemble_id %in% dup_samples,]
# ------------------------------------------------------ #
# Keep the first occurrence of each ensemble_id and remove duplicates
cibersort_expr <- upGI_raw_counts %>%
  distinct(ensemble_id, .keep_all = TRUE)
cibersort_expr <- column_to_rownames(cibersort_expr, var = "ensemble_id")
cibersort_expr_clean <- cibersort_expr[,-1]
# Also remove those genes whose gene length is not available
genes_with_lengths <- intersect(rownames(cibersort_expr_clean), names(lengths)) #59359 genes whose gene lengths are known
filtered_expr_matrix <- cibersort_expr_clean[genes_with_lengths, ]
all(rownames(filtered_expr_matrix) %in% names(lengths)) #TRUE
library(scuttle)

cibersort_tpm_matrix <- calculateTPM(filtered_expr_matrix, lengths = lengths)
cibersort_tpm_matrix <- as.data.frame(cibersort_tpm_matrix)
# Now, find the HGNC symbols of ensemble_id in cibersort_tpm_matrix
library(tibble)
cibersort_tpm_matrix <- rownames_to_column(cibersort_tpm_matrix, var = "ensembl_gene_id")
ensembl_con <- useEnsembl("ensembl", dataset = 'hsapiens_gene_ensembl', mirror ="us")

# Query BioMart using for gene names
coread_expr_biomart <- getBM(
  attributes = c('external_gene_name', 'ensembl_gene_id_version','ensembl_gene_id','external_synonym','hgnc_symbol', 'gene_biotype'),
  filters = "ensembl_gene_id",
  values = cibersort_tpm_matrix$ensembl_gene_id,
  mart = ensembl_con
)
# 3. Merge by that column
tpm_matrix_hgnc <- merge(
  cibersort_tpm_matrix,
  coread_expr_biomart,
  by = "ensembl_gene_id",
  all.x = TRUE      # keeps all your TPM rows even if annotation is missing
) #43953, 611
tpm_matrix_hgnc <- tpm_matrix_hgnc %>%
  dplyr:: select(
    ensembl_gene_id,
    ensembl_gene_id_version,
    external_gene_name,
    external_synonym,
    hgnc_symbol,
    dplyr:: everything()
  )
library(readr)
LM22 <- read.delim("/home/shameen/Downloads/Objective_2/ESCA_STAD/CIBERSORT/LM22.txt")
LM22 <- as.data.frame(LM22)
length(setdiff(LM22$Gene.symbol, tpm_matrix_hgnc$hgnc_symbol)) #28
length(setdiff(LM22$Gene.symbol, tpm_matrix_hgnc$external_synonym)) # 499
length(setdiff(LM22$Gene.symbol, tpm_matrix_hgnc$external_gene_name)) # 28
# Change all the gene symbols in tpm_matrix_hgnc according to the gene symbols in LM22
not.common <- setdiff(LM22$Gene.symbol, tpm_matrix_hgnc$hgnc_symbol)
# Convert the gene name(hgnc symbol) in tpm_matrix_hgnc to match LM22 mtx
gene_syn_for_hgnc <- tpm_matrix_hgnc[tpm_matrix_hgnc$external_synonym %in% not.common,]

tpm_matrix_hgnc$hgnc_symbol[tpm_matrix_hgnc$external_synonym %in% not.common] <-
  tpm_matrix_hgnc$external_synonym[tpm_matrix_hgnc$external_synonym %in% not.common]
# Re-check now
length(setdiff(LM22$Gene.symbol,tpm_matrix_hgnc$hgnc_symbol )) # Now 7 mismatches(prev 28)
# swap just those two names in your Gene.symbol column
tpm_matrix_hgnc$hgnc_symbol[tpm_matrix_hgnc$hgnc_symbol == "TOP6BL"] <- "C11orf80"
tpm_matrix_hgnc$hgnc_symbol[tpm_matrix_hgnc$hgnc_symbol == "RADX"]  <- "CXorf57"
tpm_matrix_hgnc_clean <- tpm_matrix_hgnc %>%
  distinct(hgnc_symbol, .keep_all = TRUE)
tpm_matrix_hgnc_clean <- tpm_matrix_hgnc_clean[tpm_matrix_hgnc_clean$hgnc_symbol != "",]
tpm_matrix_hgnc_clean <- tpm_matrix_hgnc_clean %>%
  dplyr::select(
    ensembl_gene_id,ensembl_gene_id_version,external_gene_name,external_synonym,hgnc_symbol,gene_biotype,
    dplyr:: everything()
  )
cibersort_tpm_input <- tpm_matrix_hgnc_clean[, -c(1:4,6)]
# To check if the matrix is log-transformed or not; If the max value > 50 , matrix is in non-log TPM scale. If max_val < 50 → matrix is in log2 scale
print(max(as.matrix(cibersort_tpm_input[ , -1]), na.rm = TRUE))
colnames(cibersort_tpm_input)[1] <- "Gene.symbol"
# write.table(cibersort_tpm_input,
#             file = "CIBERSORTx_mixture.txt",
#             sep = "\t", quote = FALSE, row.names = FALSE)

# -----------------### Plots generation from CIBERSORT results ###----------------------------------------
library(readr)
CIBERSORTx_esca_stad_Job10_Results <- read_csv("/home/shameen/Downloads/Objective_2/ESCA_STAD/CIBERSORT/CIBERSORTx_esca_stad_Job10_Results.csv")
UpGI_msi_status <- read_csv("~/Downloads/Objective_2/ESCA_STAD/ESCA_STAD_MSI_Status.csv")
# see what columns you have
glimpse(CIBERSORTx_esca_stad_Job10_Results)
glimpse(UpGI_msi_status)
# rename columns
names(CIBERSORTx_esca_stad_Job10_Results)[names(CIBERSORTx_esca_stad_Job10_Results) == "Mixture"] <- "Sample"
names(UpGI_msi_status)[names(UpGI_msi_status) == "...1"] <- "Sample"
UpGI_msi_status <- UpGI_msi_status[,-2]
UpGI_msi_status_only <- column_to_rownames(UpGI_msi_status, var = "Sample")
# Use samples with p-values <0.05
CIBERSORT_results <- CIBERSORTx_esca_stad_Job10_Results[CIBERSORTx_esca_stad_Job10_Results$`P-value` < 0.05,]
### ------ for Relative data i.e fractions/proportions/percentages ----------
CIBERSORT_results <- CIBERSORT_results[,-c(24:26)]
CIBERSORT_results <- column_to_rownames(CIBERSORT_results, var = "Sample")
# Check rowsum
rowSums(CIBERSORT_results)
#Convert the rownames to col
CIBERSORT_results_rel_plot <- rownames_to_column(CIBERSORT_results, var = "Sample")
# Melt to long format
long_rel <- reshape2::melt(CIBERSORT_results_rel_plot, id.vars = "Sample", variable.name = "CellType", value.name = "Proportion")
# Stacked barplot of relative proportions (per sample)
ggplot(long_rel, aes(x=Sample, y=Proportion, fill=CellType)) +
  geom_bar(stat="identity") +
  ylab("Relative Proportion") +
  xlab("Sample") +
  theme_minimal() +
  theme(axis.text.x=element_blank(), axis.ticks.x=element_blank()) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1))

# Stacked barplot of relative proportions (all sample)
# For mean proportions for each cell type, aggregated across all samples.
summary_rel <- aggregate(Proportion ~ CellType, data=long_rel, mean)
ggplot(summary_rel, aes(x="All Samples", y=Proportion, fill=CellType)) +
  geom_bar(stat="identity", width=0.5) +
  ylab("Mean Relative Proportion") +
  xlab("") +
  theme_minimal() +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1))

# Which immune cells have higher mean relative proportion ? #
summary_rel_sorted <- summary_rel %>% 
  arrange(desc(Proportion))   # Sort the proportions in descending order

## ----- To compare mean immune‐cell fractions across the three MSI groups (MSI-H, MSI-L, MSS) ### -----
# Convert the rownames back to colnames
UpGI_msi_status_only <- rownames_to_column(UpGI_msi_status_only, var = "Sample")
# Merge long_rel and COREAD_msi_status
long_rel_msi <- long_rel %>%
  left_join(UpGI_msi_status_only, by = "Sample")
# Calculate mean proportion per (MSI_status, CellType)
# summary_msi contains the average proportion for each immune cell type, separately calculated for each MSI status group (MSI-H and MSS)
summary_msi <- long_rel_msi %>%
  group_by(MSI_Status, CellType) %>%
  summarize(MeanProp = mean(Proportion), .groups = "drop")
# Plot: stacked bar of mean proportions for each MSI group
ggplot(summary_msi, aes(x = MSI_Status, y = MeanProp, fill = CellType)) +
  geom_bar(stat = "identity") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = "MSI Status", y = "Mean Relative Proportion", fill = "Cell Type") +
  theme_minimal()
ggsave("summary_msi_plot_updated.pdf", plot = summary_msi_plot, width = 10, height = 7, units = "in")

#  Prepare summary with labels(to show mean proportions as percentages)
summary_msi <- long_rel_msi %>%
  group_by(MSI_Status, CellType) %>%
  summarize(
    MeanProp = mean(Proportion),
    .groups = "drop"
  ) %>%
  # Create a text label, e.g. "12.3%"
  mutate(label = paste0(round(MeanProp * 100, 1), "%"))
# Plot: stacked bar of mean proportions for each MSI group with mean percentage printed
ggplot(summary_msi, aes(x = MSI_Status, y = MeanProp, fill = CellType)) +
  geom_bar(stat = "identity") +
  # Add text labels in the middle of each segment
  geom_text(
    aes(label = label),
    position = position_stack(vjust = 0.5),
    size = 3      # adjust size as needed
  ) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    x = "MSI Status",
    y = "Mean Relative Proportion",
    fill = "Cell Type",
    title = "Mean Immune Cell Proportions by MSI Status"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, vjust = 0.5),
    legend.position = "right"
  )

library(tidyr)
summary_msi_table <- summary_msi %>%
  pivot_wider(
    names_from = CellType,
    values_from = MeanProp
  )



## -------------------- Perform KW and Dunn's Test ------------------------------ ####
library(broom)
kw_tests <- long_rel_msi %>%
  group_by(CellType) %>% #Tells R to analyze each immune cell type separately.
  do(tidy(kruskal.test(Proportion ~ MSI_Status, data = .))) %>% # Perform kruskal-wallis test to see if proportions differ across MSI groups, tidy() cleans the test result into a simple table
  arrange(p.value) # Sort the results so the most statistically sign results(smallest p-values) come first
View(kw_tests)
kw_tests_0.05 <- kw_tests[kw_tests$p.value < 0.05,] # Filter rows where p-value < 0.05


summary_msi_table_sigf <- column_to_rownames(summary_msi_table, var = "MSI_Status")
summary_msi_table_sigf <- summary_msi_table_sigf[,colnames(summary_msi_table_sigf) %in% sig_celltypes]
summary_msi_table_sigf <- summary_msi_table_sigf * 100

# Extracts just the names of those significant immune cell types
sig_celltypes <- kw_tests_0.05$CellType
length(sig_celltypes) # factor, it means Internally, R assigns numbers to each unique value
# Filter your main data for these cell types
long_rel_msi_sig <- long_rel_msi %>%
  filter(CellType %in% sig_celltypes)
ggboxplot(
  long_rel_msi_sig, 
  x = "MSI_Status", #MSI group on x-axis (MSI-H, MSI-L, MSS)
  y = "Proportion", #  Proportion of the immune cell type
  fill = "MSI_Status", #Color the boxes by MSI group
  palette = "jco",  #The Journal of Clinical Oncology (JCO) color palette 
  facet.by = "CellType",  #Make a separate boxplot for each immune cell type
  scales = "free_y", #Each plot gets its own y-axis range
  ncol = 3 # 3 plots per row
) +
  stat_compare_means(
    method = "kruskal.test", #Adds p-values from Kruskal-Wallis test directly on the boxplots
    label = "p.format", #Nicely formatted p-values
    label.y = 0.35 # Controls where the label appears on the y-axis
  ) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_minimal() +
  labs(
    x = "MSI Status",
    y = "Relative Proportion",
    title = "Significant Immune Cell Proportions by MSI Status (Kruskal-Wallis p-values)"
  ) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold")
  )

# To create individual kruskal wallis plots for each 13 significant cell types
levels(long_rel_msi_sig$CellType) # 22 cell types
long_rel_msi_sig_updated <- long_rel_msi_sig
long_rel_msi_sig_updated <- droplevels(long_rel_msi_sig_updated) # Drop unused factor levels before splitting
levels(long_rel_msi_sig_updated$CellType) # 12 cell types 
celltype_list <- split(long_rel_msi_sig_updated, long_rel_msi_sig_updated$CellType)
length(celltype_list)  # Should be 12
# Plotting loop
plot_list <- list()
for (ct in names(celltype_list)) {
  
  df_ct <- celltype_list[[ct]]
  
  p <- ggboxplot(
    df_ct, 
    x = "MSI_Status", 
    y = "Proportion", 
    fill = "MSI_Status", 
    palette = "jco"
  ) +
    stat_compare_means(
      method = "kruskal.test", 
      label = "p.format"
    ) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.2))) +
    theme_minimal() +
    labs(
      x = "MSI Status",
      y = "Relative Proportion",
      title = ct
    ) +
    theme(
      legend.position = "none"
    )
  
  plot_list[[ct]] <- p
  
  ggsave(paste0("Boxplot_", gsub("[ /]", "_", ct), ".png"), plot = p, width = 5, height = 5, units = "in")
}
library(FSA)
pairwise_results <- long_rel_msi_sig_updated %>%
  group_by(CellType) %>%
  do({
    res <- dunnTest(Proportion ~ MSI_Status, data = ., method = "bh")
    as.data.frame(res$res)  # Extract the results table from the list
  }) %>%
  ungroup()
# Get significant cell types
pairwise_results_0.05 <- pairwise_results[pairwise_results$P.adj <0.05,]
# Plot
# Determine the maximum absolute Z-score for a symmetric color scale
max_abs_z <- max(abs(pairwise_results_0.05$Z))
ggplot(pairwise_results_0.05, aes(x = Comparison, y = CellType)) +
  geom_tile(aes(fill = Z), color = "white", linewidth = 0.5) + # Add white border for separation
  geom_text(aes(label = sprintf("%.3f", P.adj)), color = "black", size = 4) + # P.adj labels
  scale_fill_gradient2(
    low = "blue",      # Color for negative Z-scores
    mid = "white",     # Color for Z-score near zero
    high = "red",      # Color for positive Z-scores
    midpoint = 0,      # Center the color scale at 0
    limits = c(-max_abs_z, max_abs_z), # Set limits for symmetry
    name = "Z-score (Difference)"
  ) +
  labs(
    title = "Dunn Test Z-scores and Adjusted P-values by Cell Type and Comparison",
    x = "Comparison",
    y = "Immune Cell Type"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1), # Rotate x-axis labels
    panel.grid.major = element_blank(), # Remove major grid lines
    panel.grid.minor = element_blank(), # Remove minor grid lines
    plot.title = element_text(hjust = 0.5, face = "bold") # Center plot title
  )

## Correlation plot ##
Cibersort_msi <- merge(CIBERSORTx_esca_stad_Job10_Results, UpGI_msi_status, by = "Sample", all.x = TRUE)
Cibersort_msi <- Cibersort_msi %>%
  dplyr::select(
    Sample,
    MSI_Status,
    dplyr::everything()
  )
Cibersort_msi_h <- Cibersort_msi[Cibersort_msi$MSI_Status == "MSI_H",] # Changed to MSI-H for consistency with common use case
Cibersort_msi_h <- Cibersort_msi_h[, -c(2,25:27)]
rownames(Cibersort_msi_h) <- NULL
Cibersort_msi_h <- column_to_rownames(Cibersort_msi_h, var = "Sample")
# 1. Calculate standard deviations for all columns
sds <- apply(Cibersort_msi_h, 2, sd)
# 2. Identify columns where the standard deviation is zero
zero_sd_cols <- names(sds[sds == 0])
# Optional: Print the names of the columns that have zero standard deviation
if (length(zero_sd_cols) > 0) {
  cat("The following immune cell types have zero standard deviation (constant values) in Cibersort_msi_h and will be excluded from correlation:\n")
  print(zero_sd_cols)
} else {
  cat("No columns with zero standard deviation found. You should not have seen the warning.\n")
}
# 3. Create a filtered data frame, excluding these columns
Cibersort_msi_h_filtered <- Cibersort_msi_h[, !colnames(Cibersort_msi_h) %in% zero_sd_cols]

# 4. Now, calculate the Pearson correlation matrix on the filtered data
correlation_matrix_msi_h <- cor(Cibersort_msi_h_filtered, method = "pearson")
library(corrplot)
corrplot(correlation_matrix_msi_h,
         method = "circle",
         type = "upper",
         tl.col = "black",
         tl.srt = 45,
         diag = FALSE,
         # title = "Immune Cell Correlations in MSI-H Tumors (Filtered)", # <--- REMOVE OR COMMENT OUT THIS LINE
         mar = c(0,0,1,0)) # You might still need to adjust margins even without a title
View(correlation_matrix_msi_h)
library(Hmisc)  

# --- 1. Calculate correlations and raw p-values ---
# rcorr requires a matrix, so convert your filtered data frame
rcorr_results_msi_h <- Hmisc::rcorr(as.matrix(Cibersort_msi_h_filtered), type = "pearson")

# Extract the correlation matrix (r values)
r_matrix <- rcorr_results_msi_h$r

# Extract the raw p-value matrix
p_matrix <- rcorr_results_msi_h$P

# --- 2. Adjust p-values for multiple comparisons (Benjamini-Hochberg) ---
# We'll work with the upper triangle of the p-value matrix (excluding diagonal)
# to avoid redundancy and ensure correct adjustment.
p_values_vector <- p_matrix[upper.tri(p_matrix, diag = FALSE)]

# Apply Benjamini-Hochberg adjustment
q_values_vector <- p.adjust(p_values_vector, method = "BH")

# Create a new matrix for adjusted p-values (q-values) for easier filtering
q_matrix <- matrix(NA, nrow = nrow(p_matrix), ncol = ncol(p_matrix),
                   dimnames = list(rownames(p_matrix), colnames(p_matrix)))
q_matrix[upper.tri(q_matrix, diag = FALSE)] <- q_values_vector
q_matrix <- t(q_matrix) # Mirror the upper triangle to the lower
q_matrix[upper.tri(q_matrix, diag = FALSE)] <- q_values_vector # Re-fill upper triangle
diag(q_matrix) <- NA # Set diagonal to NA or 1, as self-correlation p-value is irrelevant

# --- 3. Define your criteria for "significant" correlations ---
correlation_threshold <- 0.4 # Minimum absolute correlation value
q_value_threshold <- 0.05    # Maximum adjusted p-value (q-value) for significance

# --- 4. Identify and Print Significant Correlations ---
cat("--- Significant Immune Cell Correlations in MSI-H Tumors (Filtered) ---\n")
cat(paste0("Criteria: |r| >= ", correlation_threshold, " and q-value <= ", q_value_threshold, "\n\n"))

# Iterate through the upper triangle of the correlation matrix to find pairs
found_significant <- FALSE
for (i in 1:(nrow(r_matrix) - 1)) {
  for (j in (i + 1):ncol(r_matrix)) {
    # Check if both conditions are met
    if (abs(r_matrix[i, j]) >= correlation_threshold && q_matrix[i, j] <= q_value_threshold) {
      cat(sprintf("%-40s -- %-40s: r = %.3f, q = %.4f\n",
                  rownames(r_matrix)[i], colnames(r_matrix)[j],
                  r_matrix[i, j], q_matrix[i, j]))
      found_significant <- TRUE
    }
  }
}
if (!found_significant) {
  cat("No correlations met the specified criteria in MSI-H.\n")
}
cat("\n--------------------------------------------------------------------------------\n")
# --- 5. Visualize Only the Significant Correlations (Optional but highly recommended) ---
# Create a matrix where only significant correlations are shown, others are NA
plot_matrix <- r_matrix


# Now plot this filtered matrix
# corrplot(plot_matrix,
#          method = "number", # Show actual correlation values
#          type = "upper",    # Show only the upper triangle
#          tl.col = "black",  # Color of text labels
#          tl.srt = 45,       # Rotate text labels for readability
#          diag = FALSE,      # Don't show diagonal (self-correlation)
#          na.label = " ",    # Don't show "NA" for non-significant correlations, just leave blank
#          # title = paste0("Significant Immune Cell Correlations in MSI-H (",
#          #                "|r| >= 0.4", correlation_threshold, ", q <= 0.05", q_value_threshold, ")"),
#          mar = c(0,0,1,0),  # Adjust margins
#          col = colorRampPalette(c("blue", "white", "red"))(200) # Custom color scale
# )
## Correlation plot with numbers ----------
corrplot(plot_matrix,
         method = "number",    # Show correlation values
         type = "upper",       # Upper triangle only
         tl.col = "black",     # Text label color
         tl.srt = 45,          # Rotate labels
         diag = FALSE,
         na.label = " ",
         mar = c(1, 1, 1, 1),
         col = colorRampPalette(c("blue", "white", "red"))(200),
         title = paste0("Significant Immune Cell Correlations in MSI-H"),
         # ↓ New parameters for font sizes
         tl.cex = 0.6,         # Axis labels size (X, Y labels)
         number.cex = 0.6      # Numbers inside the plot
)
## Correlation plot with circles ----------
corrplot(plot_matrix,
         method = "circle",    # Show correlation values
         type = "upper",       # Upper triangle only
         tl.col = "black",     # Text label color
         tl.srt = 45,          # Rotate labels
         diag = FALSE,
         na.label = " ",
         mar = c(1, 1, 1, 1),
         col = colorRampPalette(c("blue", "white", "red"))(200),
         
         # ↓ New parameters for font sizes
         tl.cex = 0.6,         # Axis labels size (X, Y labels)
         number.cex = 0.6      # Numbers inside the plot
)

## network-style plot -----------
# Create an empty list to store results
sig_edges <- data.frame(
  from = character(),
  to = character(),
  r = numeric(),
  q = numeric(),
  stringsAsFactors = FALSE
)

# Loop again but save results into a data frame
for (i in 1:(nrow(r_matrix) - 1)) {
  for (j in (i + 1):ncol(r_matrix)) {
    if (abs(r_matrix[i, j]) >= correlation_threshold && q_matrix[i, j] <= q_value_threshold) {
      sig_edges <- rbind(sig_edges, data.frame(
        from = rownames(r_matrix)[i],
        to = colnames(r_matrix)[j],
        r = r_matrix[i, j],
        q = q_matrix[i, j]
      ))
    }
  }
}
library(igraph)
# Create a graph object
g <- graph_from_data_frame(sig_edges, directed = FALSE)

# Set edge color based on positive/negative correlation
E(g)$color <- ifelse(E(g)$r > 0, "blue", "red")  #blue means positive and red means negative

# Set edge width proportional to strength of correlation
E(g)$width <- abs(E(g)$r) * 6   # scale factor, tweak as needed

# Set node size proportional to degree (how connected a cell is)
V(g)$size <- degree(g) * 5 + 15

# Set node labels
V(g)$label.cex <- 1.0
V(g)$label.font <- 2 # Bold labels
set.seed(123) # for reproducibility
# ----------------------------------------------------
# 1. SETUP PLOT MARGINS 
# Increase the right margin (4) slightly to give the legend more room
# Bottom, Left, Top, Right margins
par(mar=c(1, 1, 3, 4)) 

# ----------------------------------------------------
# 2. PLOT THE NETWORK
plot(g,
     layout = layout_with_fr, # force-directed layout
     vertex.color = "#A6CEE3", # Node color
     vertex.frame.color = "darkgray",
     vertex.label.color = "black",
     main = "Significant Immune Cell Correlations in MSI-H Tumors",
     sub = "Node size reflects connectivity. Line thickness reflects correlation strength (|r|)."
)

# ----------------------------------------------------
# 3. ADD LEGEND INSIDE THE MAIN PLOT AREA
legend("topright",
       # Use a small inset to push the legend slightly away from the edge
       inset = c(0.8, 0.09), 
       legend = c("Positive Correlation (r > 0)", "Negative Correlation (r < 0)"),
       col = c("#377EB8", "#E41A1C"), # Colors must match E(g)$color
       lwd = 5, # Thicker lines for clarity
       lty = 1,
       bty = "n", # No box around the legend
       cex = 1.0, 
       title = "Edge Direction",
       text.font = 2 
)

# Reset margins to default (important if you plot other things later)
par(mar=c(5.1, 4.1, 4.1, 2.1))



###------ Correlation plots for MSI-L and MSS is performed seperately in different R files ###------






#Final data preprocessing with the visualisatio and the combining the data 
#filtering the data final file
rm(list = ls())
#installing packages
install.packages("tidyverse")
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("DESeq2", force = TRUE)
install.packages("reshape2")
install.packages("conflicted")


#import the packages
library(tidyverse)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(DESeq2)
library(reshape2)
library(stringr)
library(conflicted)

#Load the data 
protein_data = read.csv("/Users/swetharose/Desktop/masters/PAH data/Results_AG_Szulcek_Proteome Global_20240502_4_replicates.tsv", sep='\t')
rna_data = read.csv("/Users/swetharose/Desktop/masters/PAH data/AG_Szulcek_RNAseq global_cufflinksstrict_genes_fpkm_tsv.txt", sep='\t')
phospho_protein_data = read.csv("/Users/swetharose/Desktop/masters/PAH data/Results_AG_Szulcek_Proteome Phosphosites_20240502_4_Replicates.tsv", sep='\t')

# Filtering Steps 
#The objective of these steps is to retain proteins that meet certain quality and consistency thresholds:
#Proteins should have no missing or ambiguous gene names.
#Proteins should have fewer than or equal to 4 isoforms to reduce complexity.
#Sequence coverage should be greater than 20% for reliable identification.
#Proteins should show expression in at least 70% of the control samples, ensuring expression consistency across the majority of samples.

#Filtering the protein
protein_data <- protein_data[!is.na(protein_data$Gene.names), ]
protein_data <- protein_data[protein_data$Gene.names != "", ]

#Filtering on protein counts <= 4. By removing proteins with high isoform counts, we focus on proteins that are more confidently identified
quantile(protein_data$Number.of.proteins, 0.5)

filtered_data <- protein_data %>%
  dplyr::filter(Number.of.proteins <= 4)
str(filtered_data)

#Percentage sequence coverage threshold <= 20% removed. Proteins with low sequence coverage are often identified with lower confidence and may not be reliably quantified.
high_coverage_data <- filtered_data %>%
  filter(Sequence.coverage.... > 20)

remaining_percentage <- nrow(high_coverage_data) / nrow(filtered_data) * 100
remaining_percentage

str(high_coverage_data)

#Expression consistency. Proteins were retained if at least 70% of individual samples per group showed non-zero expression. This filter ensures that proteins included
# this function was generated with ChatGPT 4.0 
calc_non_zero_percentage <- function(x) {
  mean(x != 0, na.rm = TRUE)
}

expression_control <- c("MVEC_control_1", "MVEC_control_2",
                        "MVEC_control_3", "MVEC_control_4")

protein_control_data <- high_coverage_data %>%
  rowwise() %>%
  mutate(non_zero_percentage = mean(c_across(all_of(expression_control)) > 0,
                                    na.rm = TRUE)) %>%
  ungroup()

head(protein_control_data$non_zero_percentage)

protein_control_data_filtered <- protein_control_data %>%
  filter(non_zero_percentage >= 0.7)
head(protein_control_data_filtered$non_zero_percentage)

protein_control_data_filtered <- protein_control_data_filtered %>%
  select(-non_zero_percentage)


nrow(protein_control_data_filtered)


expression_pah <- c("MVEC_PAH_5", "MVEC_PAH_6", "MVEC_PAH_7",
                    "MVEC_PAH_8")

protein_pah_data <- high_coverage_data %>%
  rowwise() %>%
  mutate(non_zero_percentage = mean(c_across(all_of(expression_pah)) > 0,
                                    na.rm = TRUE)) %>%
  ungroup()

head(protein_pah_data$non_zero_percentage)

protein_pah_data_filtered <- protein_pah_data %>%
  filter(non_zero_percentage >= 0.7)

protein_pah_data_filtered <- protein_pah_data_filtered %>%
  select(-non_zero_percentage)

nrow(protein_pah_data_filtered)

# adding genes of interest, that have been discarded by the filtering 

genes_of_interest <- c("MAPK8", "MAPK14", "MAPK1", "MAPK8",
                       "MAPK9", "MAPK14", "MET", "FLT1",
                       "MAPK8", "JAK2", "BCR", "ABL1",
                       "ERBB2", "CDK17", "CSK", "EDNRB",
                       "PDE5A", "PTGIS")

genes_of_interest_tibble <- tibble(Gene.names = genes_of_interest)
genes_of_interest_rows <- semi_join(protein_data,
                                    genes_of_interest_tibble,
                                    by = "Gene.names")

all_genes <- union(protein_control_data_filtered$Gene.names, #combining the two filtered files according to their gene name to get 1188 union 1128 = 1753
                   protein_pah_data_filtered$Gene.names)

# Filter and retain only the rows in protein_control_data_filtered that are present in all_genes
control_with_all_genes <- protein_data %>%
  semi_join(tibble(Gene.names = all_genes), by = "Gene.names")
# Filter and retain only the rows in protein_pah_data_filtered that are present in all_genes
pah_with_all_genes <- protein_data %>%
  semi_join(tibble(Gene.names = all_genes), by = "Gene.names")

# Add genes of interest rows to control dataset
control_with_all_genes <- bind_rows(control_with_all_genes, genes_of_interest_rows) %>%
  distinct(Gene.names, .keep_all = TRUE)
pah_with_all_genes <- bind_rows(pah_with_all_genes, genes_of_interest_rows) %>%
  distinct(Gene.names, .keep_all = TRUE)


# Add the genes of interest to both datasets
control_with_all_genes <- bind_rows(control_with_all_genes, genes_of_interest_rows) # 1779 + 18 gene of intrest = 1797
pah_with_all_genes <- bind_rows(pah_with_all_genes, genes_of_interest_rows)         # 1768 + 18 gene of intrest = 1786

# Remove duplicates
control_with_all_genes <- distinct(control_with_all_genes) # NUMBER OF duplicates present = 5
pah_with_all_genes <- distinct(pah_with_all_genes)        # NUMBER OF duplicates present = 3


nrow(pah_with_all_genes) # 1789
nrow(control_with_all_genes) # 1796

#Prepare Proteins for Pipeline
# protein control data
cols <- c("Majority.protein.IDs", "Gene.names", "MVEC_control_1",
          "MVEC_control_2", "MVEC_control_3", "MVEC_control_4")

protein_data_control <- control_with_all_genes %>% select(all_of(cols))
protein_data_control <- separate(protein_data_control, Gene.names,
                                 into = c("gene_name", "rest"),
                                 sep = ";", extra = "drop")
protein_data_control <- protein_data_control %>% select(-rest)
protein_data_control <- separate(protein_data_control, Majority.protein.IDs,
                                 into = c("ref_seq", "rest"),
                                
                                 sep = ";", extra = "drop")
protein_data_control <- protein_data_control %>% select(-rest)
summary(protein_data_control)


#protein PAH data
cols <- c("Majority.protein.IDs", "Gene.names", "MVEC_PAH_5",
          "MVEC_PAH_6", "MVEC_PAH_7", "MVEC_PAH_8")

protein_data_pah <- pah_with_all_genes %>% select(all_of(cols))
protein_data_pah <- separate(protein_data_pah, Gene.names,
                             into = c("gene_name", "rest"),
                             sep = ";", extra = "drop")
protein_data_pah <- protein_data_pah %>% select(-rest)
protein_data_pah <- separate(protein_data_pah, Majority.protein.IDs,
                             into = c("ref_seq", "rest"),
                             sep = ";", extra = "drop")
protein_data_pah <- protein_data_pah %>% select(-rest)

summary(protein_data_pah)


#normalization control
counts <- as.matrix(protein_data_control[, -c(1, 2)])
rownames(counts) <- protein_data_control$gene_name

sample_info <- data.frame(
  row.names = colnames(counts),
  condition = c("MVEC_control_1", "MVEC_control_2",
                "MVEC_control_3", "MVEC_control_4")
)
col_means <- apply(counts, 2, mean, na.rm = TRUE)
col_sds <- apply(counts, 2, sd, na.rm = TRUE)
#col_means <- apply(counts, 2, mean)
#col_sds <- apply(counts, 2, sd)
normalized_matrix <- sweep(counts, 2, col_means, "-")
normalized_matrix <- sweep(normalized_matrix, 2, col_sds, "/")

normalized_df <- as.data.frame(normalized_matrix)
normalized_df$gene_name <- rownames(normalized_df)
normalized_df$ref_seq <- protein_data_control$ref_seq


normalized_df <- normalized_df[, c("gene_name", "ref_seq",
                                   setdiff(names(normalized_df),
                                           c("gene_name", "ref_seq")))]
rownames(normalized_df) <- NULL

summary(normalized_df)
str(normalized_df)

protein_data_control <- normalized_df

#normalization pah
counts <- as.matrix(protein_data_pah[, -c(1, 2)])
rownames(counts) <- protein_data_pah$gene_name

sample_info <- data.frame(
  row.names = colnames(counts),
  condition = c("MVEC_PAH_5", "MVEC_PAH_6", "MVEC_PAH_7", "MVEC_PAH_8")
)
col_means <- apply(counts, 2, mean, na.rm = TRUE)
col_sds <- apply(counts, 2, sd, na.rm = TRUE)
#col_means <- apply(counts, 2, mean)
#col_sds <- apply(counts, 2, sd)
normalized_matrix <- sweep(counts, 2, col_means, "-")
normalized_matrix <- sweep(normalized_matrix, 2, col_sds, "/")

normalized_df <- as.data.frame(normalized_matrix)
normalized_df$gene_name <- rownames(normalized_df)
normalized_df$ref_seq <- protein_data_pah$ref_seq

normalized_df <- normalized_df[, c("gene_name", "ref_seq",
                                   setdiff(names(normalized_df),
                                           c("gene_name", "ref_seq")))]
rownames(normalized_df) <- NULL

summary(normalized_df)
str(normalized_df)
protein_data_pah <- normalized_df
#Combining#--------------------------------------------
# Combine protein_data_pah and protein_data_control based on gene_name
combined_data <- merge(protein_data_pah, protein_data_control, by = "gene_name", all = TRUE)
# Save the combined data to a CSV file
output_file <- "/Users/swetharose/Desktop/masters/separate/combined_normalised_no_missing_protein_data.csv"
write.csv(combined_data, file = output_file, row.names = FALSE)
# Print a message to confirm the operation
cat("Combined data based on gene_name has been saved to:", output_file)

#Visualization#--------------------------------------------------------------------------------------------------------------------------#
library(ggplot2)
library(dplyr)

# Combine PAH and control datasets for visualization
protein_data_control$group <- "Control"
protein_data_pah$group <- "PAH"

# Gather data for long-format plotting
combined_data <- bind_rows(protein_data_control, protein_data_pah) %>%
  pivot_longer(
    cols = starts_with("MVEC"), 
    names_to = "sample", 
    values_to = "expression"
  )

# Boxplot
ggplot(combined_data, aes(x = sample, y = expression, fill = group)) +
  geom_boxplot(outlier.colour = "red", alpha = 0.7) +
  labs(title = "Distribution of Normalized Expression Values",
       x = "Samples",
       y = "Normalized Expression") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
# Density plot
ggplot(combined_data, aes(x = expression, fill = group)) +
  geom_density(alpha = 0.6) +
  labs(title = "Density Plot of Normalized Expression Values",
       x = "Normalized Expression",
       y = "Density") +
  facet_wrap(~ group) +
  theme_minimal()
# Violin plot
ggplot(combined_data, aes(x = sample, y = expression, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.7) +
  labs(title = "Violin Plot of Normalized Expression Values",
       x = "Samples",
       y = "Normalized Expression") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Create histograms for each sample in the normalized data
library(ggplot2)

# CONTROL Convert the normalized data from wide to long format for easier plotting
normalized_long <- protein_data_control %>%
  pivot_longer(
    cols = starts_with("MVEC_control"),
    names_to = "sample",
    values_to = "expression"
  )

# Generate histograms using ggplot2
ggplot(normalized_long, aes(x = expression)) +
  geom_histogram(binwidth = 0.5, fill = "blue", color = "black", alpha = 0.7) +
  facet_wrap(~ sample, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "Histograms of Normalized Expression Values",
    x = "Normalized Expression",
    y = "Frequency"
  )
#PAH Convert the normalized data from wide to long format for easier plotting
normalized_long <- protein_data_pah %>%
  pivot_longer(
    cols = starts_with("MVEC_PAH"),
    names_to = "sample",
    values_to = "expression"
  )

# Generate histograms using ggplot2
ggplot(normalized_long, aes(x = expression)) +
  geom_histogram(binwidth = 0.5, fill = "blue", color = "black", alpha = 0.7) +
  facet_wrap(~ sample, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "Histograms of Normalized Expression Values",
    x = "Normalized Expression",
    y = "Frequency"
  )

#Visualization#--------------------------------------------------------------------------------------------------------------------------#
#combining groups and saving
protein_control <- list(groupA = protein_data_control)
protein_pah <- list(groupB = protein_data_pah)

protein_data <-  c(protein_control, protein_pah)

protein_data$groupA[1:3, 1:5]
protein_data$groupB[1:3, 1:5]

saveRDS(protein_data,
        file = "/Users/swetharose/Desktop/masters/protein_data_final.rds")

#Prepare mRNA for Pipeline----------------------------------------------------------------------------------------------------------------------#

# Filtering and normalization rna -- Control  ------------------------------

#rna cols control
cols <- c("feature",
          "normal_PMVECs_complete_medium_control_NR03_825090",
          "normal_PMVECs_complete_medium_control_NR08_825132",
          "normal_PMVECs_complete_medium_control_NR10_825120",
          "normal_PMVECs_complete_medium_control_NR24_825084",
          "normal_PMVECs_complete_medium_control_RS22_825096")

# filter for control data
rna_data_control <- rna_data %>%
  select(all_of(cols)) %>%
  rename("NR03_825090" = "normal_PMVECs_complete_medium_control_NR03_825090",
         "NR08_825132" = "normal_PMVECs_complete_medium_control_NR08_825132",
         "NR10_825120" = "normal_PMVECs_complete_medium_control_NR10_825120",
         "NR24_825084" = "normal_PMVECs_complete_medium_control_NR24_825084",
         "RS22_825096" = "normal_PMVECs_complete_medium_control_RS22_825096")

rna_data_control <- separate(rna_data_control, feature,
                             into = c("gene_name", "location"), sep = ",")
rna_data_control <- rna_data_control %>% select(-location)
rna_data_control <- separate(rna_data_control, gene_name,
                             into = c("gene_name", "rest"), sep = ";",
                             extra = "drop")
rna_data_control <- rna_data_control %>% select(-rest) %>% 
  distinct(gene_name, .keep_all = TRUE)

summary(rna_data_control)
str(rna_data_control)

#filtering
intersecting_genes_c <- intersect(rna_data_control$gene_name,
                                  protein_data_control$gene_name)
rna_data_c <- rna_data_control[rna_data_control$gene_name %in% intersecting_genes_c, ] # 1109
rna_data_control <- rna_data_c
rownames(rna_data_control) <- NULL
head(rna_data_control)
summary(rna_data_control)

# ---------------- normalization ---------------- #
rna_data_control[, -1] <- lapply(rna_data_control[, -1], as.integer)
counts <- as.matrix(rna_data_control[, -1])

rownames(counts) <- rna_data_control$gene_name

sample_info <- data.frame(
  row.names = colnames(counts),
  condition = c("NR03_825090", "NR08_825132",
                "NR10_825120", "NR24_825084", "RS22_825096")
)

dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = sample_info,
                              design = ~ condition)
rlog_counts <- rlog(dds)

normalized_counts <- assay(rlog_counts)

normalized_counts <- as.data.frame(normalized_counts)
normalized_counts$gene_name <- rownames(normalized_counts)
normalized_counts <- normalized_counts[, c("gene_name",
                                           setdiff(names(normalized_counts),
                                                   "gene_name"))]

rownames(normalized_counts) <- NULL
summary(normalized_counts)
str(normalized_counts)
rna_data_control <- normalized_counts

# Visualization of rna - control ------------------------------------------

# Load necessary library
library(ggplot2)
library(tidyr)

# Prepare the data for visualization
# Convert normalized counts into long format for ggplot
rna_data_long <- normalized_counts %>%
  pivot_longer(-gene_name, names_to = "sample", values_to = "normalized_expression")

# Create histograms for each sample
ggplot(rna_data_long, aes(x = normalized_expression)) +
  geom_histogram(binwidth = 0.2, fill = "blue", color = "black", alpha = 0.7) +
  facet_wrap(~ sample, scales = "free") +
  theme_minimal() +
  labs(
    title = "Histograms of Normalized RNA Expression Values",
    x = "Normalized Expression",
    y = "Frequency"
  ) +
  theme(
    strip.text = element_text(size = 10, face = "bold"),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  )

# Filtering and normalization of RNA - PAH --------------------------------
#rna cols PAH
cols = c("feature", "PAH_PMVECs_complete_medium_fPAH_SMAD9_RS28_825102",
         "PAH_PMVECs_complete_medium_iPAH_RS19_825138", 
         "PAH_PMVECs_complete_medium_iPAH_RS33_825108",
         "PAH_PMVECs_complete_medium_iPAH_RS32_825126",
         "PAH_PMVECs_complete_medium_fPAH_BMPRII_RS39_825114")

# filter for pah data
rna_data_pah <- rna_data %>% 
  select(cols) %>% 
  rename("RS28_825102" = "PAH_PMVECs_complete_medium_fPAH_SMAD9_RS28_825102",
         "RS19_825138" = "PAH_PMVECs_complete_medium_iPAH_RS19_825138",
         "RS33_825108" = "PAH_PMVECs_complete_medium_iPAH_RS33_825108",
         "RS32_825126" = "PAH_PMVECs_complete_medium_iPAH_RS32_825126",
         "RS39_825114" = "PAH_PMVECs_complete_medium_fPAH_BMPRII_RS39_825114")

rna_data_pah <- separate(rna_data_pah, feature,
                         into = c("gene_name", "location"),
                         sep = ",")
rna_data_pah <- rna_data_pah %>% select(-location)
rna_data_pah <- separate(rna_data_pah, gene_name,
                         into = c("gene_name", "rest"),
                         sep = ";", extra = "drop")
rna_data_pah <- rna_data_pah %>% select(-rest) %>% 
  distinct(gene_name, .keep_all = TRUE)

#filtering
intersecting_genes_c <- intersect(rna_data_control$gene_name,
                                  protein_data_control$gene_name)
rna_data_c <- rna_data_control[rna_data_control$gene_name %in% intersecting_genes_c, ] # 1109
intersecting_genes_pah <- intersect(rna_data_pah$gene_name,
                                    protein_data_pah$gene_name)
rna_data_pah <- rna_data_pah[rna_data_pah$gene_name %in% intersecting_genes_pah, ] # 1174

rna_data_control <- rna_data_c
rna_data_pah <- rna_data_pah

rownames(rna_data_control) <- NULL
rownames(rna_data_pah) <- NULL

head(rna_data_control)
head(rna_data_pah)
summary(rna_data_control)
summary(rna_data_pah)
# ---------------- normalization ---------------- #
rna_data_pah[, -1] <- lapply(rna_data_pah[, -1], as.integer)
counts <- as.matrix(rna_data_pah[, -1])

rownames(counts) <- rna_data_pah$gene_name

sample_info <- data.frame(
  row.names = colnames(counts),
  condition = c("RS28_825102", "RS19_825138",
                "RS33_825108", "RS32_825126",
                "RS39_825114") 
)

dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = sample_info,
                              design = ~ condition)
rlog_counts <- rlog(dds)

normalized_counts <- assay(rlog_counts)

normalized_counts <- as.data.frame(normalized_counts)
normalized_counts$gene_name <- rownames(normalized_counts)
normalized_counts <- normalized_counts[, c("gene_name",
                                           setdiff(names(normalized_counts),
                                                   "gene_name"))]

rownames(normalized_counts) <- NULL
summary(normalized_counts)
str(normalized_counts)
rna_data_pah <- normalized_counts

# combine the two based on the gene names 
combined_data <- merge(
  rna_data_control, rna_data_pah,
  by = "gene_name", # Match rows based on gene_name
  all = FALSE       # Keep only matching rows (inner join)
)
# View the combined data
head(combined_data)
summary(combined_data)
#save the combined file 
output_file <- "/Users/swetharose/Desktop/masters/separate/combined_normalised_no_missing_rna_data.csv"
write.csv(combined_data, file = output_file, row.names = FALSE)

# Visualization of rna -PAH -----------------------------------------------


# Load necessary libraries
library(ggplot2)
library(tidyr)

# Transform the normalized data into a long format for ggplot
rna_data_pah_long <- normalized_counts %>%
  pivot_longer(
    cols = -gene_name, 
    names_to = "Sample", 
    values_to = "Normalized_Expression"
  )

# Plot histograms for each sample
ggplot(rna_data_pah_long, aes(x = Normalized_Expression)) +
  geom_histogram(binwidth = 0.5, fill = "blue", color = "black") +
  facet_wrap(~ Sample, scales = "free") +
  labs(
    title = "Histograms of Normalized RNA Expression Values",
    x = "Normalized Expression",
    y = "Frequency"
  ) +
  theme_minimal()


# combine the two based on the gene names 
combined_data <- merge(
  rna_data_control, rna_data_pah,
  by = "gene_name", # Match rows based on gene_name
  all = FALSE       # Keep only matching rows (inner join)
)
# View the combined data
head(combined_data)
summary(combined_data)
#save the combined file 
output_file <- "/Users/swetharose/Desktop/masters/separate/combined_normalised_rna_data.csv"
write.csv(combined_data, file = output_file, row.names = FALSE)
#_____________________________________________________________________________________________

# Visualization of RNA  ---------------------------------------------------

# Load required library
library(ggplot2)
library(reshape2)

# Melt the data for visualization (control group)
rna_data_control_melted <- melt(rna_data_control, id.vars = "gene_name", 
                                variable.name = "sample", value.name = "expression")

# Melt the data for visualization (PAH group)
rna_data_pah_melted <- melt(rna_data_pah, id.vars = "gene_name", 
                            variable.name = "sample", value.name = "expression")

# Plot histograms for the control group
control_histograms <- ggplot(rna_data_control_melted, aes(x = expression)) +
  geom_histogram(binwidth = 0.5, fill = "blue", color = "black") +
  facet_wrap(~sample, scales = "free_y") +
  labs(title = "Histograms of RNA Expression Values (Control)",
       x = "Normalized Expression", y = "Frequency") +
  theme_minimal()

# Plot histograms for the PAH group
pah_histograms <- ggplot(rna_data_pah_melted, aes(x = expression)) +
  geom_histogram(binwidth = 0.5, fill = "blue", color = "black") +
  facet_wrap(~sample, scales = "free_y") +
  labs(title = "Histograms of RNA Expression Values (PAH)",
       x = "Normalized Expression", y = "Frequency") +
  theme_minimal()

# Display the histograms
print(control_histograms)
print(pah_histograms)

# Combining RNA -----------------------------------------------------------

# Combining the two groups 
mrna_control <- list(groupA = rna_data_control)
mrna_pah <- list(groupB = rna_data_pah)

mrna_data <-  c(mrna_control, mrna_pah)

mrna_data$groupA[1:3, 1:5]
mrna_data$groupB[1:3, 1:5]

saveRDS(mrna_data,
        file = "/Users/swetharose/Desktop/masters/mrna_data_final.rds")

#Prepare Phosphosites for Pipeline ----------------------------------------------------------------------------------------------------------------------#

# Filtering and normalization Control -------------------------------------
#phospho protein control data
cols = c("Unique.identifier",
         "Leading.proteins",
         "Gene.names",
         "MVEC_control_1",
         "MVEC_control_2",
         "MVEC_control_3",
         "MVEC_control_4")

phospho_protein_data_control = phospho_protein_data %>% select(cols)
phospho_protein_data_control <- separate(phospho_protein_data_control,
                                         Leading.proteins,
                                         into = c("Protein", "rest"),
                                         sep = ";", extra = "drop")
phospho_protein_data_control <- phospho_protein_data_control %>% select(-rest)
phospho_protein_data_control <- separate(phospho_protein_data_control,
                                         Gene.names,
                                         into = c("Gene.names", "rest"),
                                         sep = ";", extra = "drop")
phospho_protein_data_control <- phospho_protein_data_control %>% select(-rest)

head(phospho_protein_data_control)
summary(phospho_protein_data_control)

#filtering
intersecting_genes_c <- intersect(phospho_protein_data_control$Gene.names,
                                  protein_data_control$gene_name) # 461
phospho_protein_data_control <- phospho_protein_data_control[phospho_protein_data_control$Gene.names %in% intersecting_genes_c, ] # 2116

rownames(phospho_protein_data_control) <- NULL
head(phospho_protein_data_control)
summary(phospho_protein_data_control) # 2092 -> 2116

#normalization control
counts <- as.matrix(phospho_protein_data_control[, -c(1, 2, 3)])
rownames(counts) <- phospho_protein_data_control$Unique.identifier

sample_info <- data.frame(
  row.names = colnames(counts),
  condition = c("MVEC_control_1", "MVEC_control_2",
                "MVEC_control_3", "MVEC_control_4") 
)

col_means <- apply(counts, 2, mean)
col_sds <- apply(counts, 2, sd)
normalized_matrix <- sweep(counts, 2, col_means, "-")
normalized_matrix <- sweep(normalized_matrix, 2, col_sds, "/")

normalized_df <- as.data.frame(normalized_matrix)
normalized_df$Unique.identifier <- rownames(normalized_df)
normalized_df$Protein <- phospho_protein_data_control$Protein
normalized_df$gene_name <- phospho_protein_data_control$Gene.names

normalized_df <- normalized_df[, c("gene_name", "Protein",
                                   "Unique.identifier",
                                   setdiff(names(normalized_df),
                                           c("gene_name", "Protein",
                                             "Unique.identifier")))]
rownames(normalized_df) <- NULL

summary(normalized_df)
phospho_protein_data_control <- normalized_df
# Filtering and normalization PAH ---------------------------------------------
#phospho protein PAH data
cols = c("Unique.identifier", "Leading.proteins",
         "Gene.names", "MVEC_PAH_5", "MVEC_PAH_6",
         "MVEC_PAH_7", "MVEC_PAH_8")

phospho_protein_data_pah = phospho_protein_data %>% select(cols)
phospho_protein_data_pah <- separate(phospho_protein_data_pah,
                                     Leading.proteins,
                                     into = c("Protein", "rest"),
                                     sep = ";", extra = "drop")
phospho_protein_data_pah <- phospho_protein_data_pah %>% select(-rest)
phospho_protein_data_pah <- separate(phospho_protein_data_pah,
                                     Gene.names,
                                     into = c("Gene.names", "rest"),
                                     sep = ";", extra = "drop")
phospho_protein_data_pah <- phospho_protein_data_pah %>% select(-rest)

head(phospho_protein_data_pah)
summary(phospho_protein_data_pah)

#filtering
intersecting_genes_c <- intersect(phospho_protein_data_control$gene_name,
                                  protein_data_control$gene_name) # 461
phospho_protein_data_control <- phospho_protein_data_control[phospho_protein_data_control$gene_name %in% intersecting_genes_c, ] # 2116

intersecting_genes_pah <- intersect(phospho_protein_data_pah$Gene.names,
                                    protein_data_pah$gene_name) # 408
phospho_protein_data_pah <- phospho_protein_data_pah[phospho_protein_data_pah$Gene.names %in% intersecting_genes_pah, ] # 1836

rownames(phospho_protein_data_control) <- NULL
rownames(phospho_protein_data_pah) <- NULL
head(phospho_protein_data_control)
head(phospho_protein_data_pah)
summary(phospho_protein_data_control) # 2092 -> 2116
summary(phospho_protein_data_pah) # 1820 -> 1836
#normalization PAH
counts <- as.matrix(phospho_protein_data_pah[, -c(1, 2, 3)])
rownames(counts) <- phospho_protein_data_pah$Unique.identifier

sample_info <- data.frame(
  row.names = colnames(counts),
  condition = c("MVEC_PAH_5", "MVEC_PAH_6",
                "MVEC_PAH_7", "MVEC_PAH_8")
)

col_means <- apply(counts, 2, mean)
col_sds <- apply(counts, 2, sd)
normalized_matrix <- sweep(counts, 2, col_means, "-")
normalized_matrix <- sweep(normalized_matrix, 2, col_sds, "/")

normalized_df <- as.data.frame(normalized_matrix)
normalized_df$Unique.identifier <- rownames(normalized_df)
normalized_df$Protein <- phospho_protein_data_pah$Protein
normalized_df$gene_name <- phospho_protein_data_pah$Gene.names

normalized_df <- normalized_df[, c("gene_name", "Protein",
                                   "Unique.identifier",
                                   setdiff(names(normalized_df),
                                           c("gene_name", "Protein",
                                             "Unique.identifier")))]
rownames(normalized_df) <- NULL

summary(normalized_df)
phospho_protein_data_pah <- normalized_df
# combine the two based on the gene names 
comb_data <- merge(
  phospho_protein_data_control, phospho_protein_data_pah,
  by = "Unique.identifier", # Match rows based on gene_name
  all = FALSE       # Keep only matching rows (inner join)
)
# View the combined data
head(comb_data)
summary(comb_data)
#save the combined file 
output_file <- "/Users/swetharose/Desktop/masters/separate/combined_normalised_no_missing_phospho_data.csv"
write.csv(comb_data, file = output_file, row.names = FALSE)
#_____________________________________________________________________________________________


# Phospho-protein visualization -------------------------------------------


#visualise the phospho protein data :
# Visualization of histograms for normalized data
# Histograms for each sample in phospho_protein_data_control
control_columns <- setdiff(names(phospho_protein_data_control), c("gene_name", "Protein", "Unique.identifier"))
par(mfrow = c(2, 2)) # Set layout for 2x2 plots
for (col in control_columns) {
  hist(phospho_protein_data_control[[col]],
       breaks = 50,
       col = "blue",
       main = paste("Histogram - Control:", col),
       xlab = "Normalized Value",
       ylab = "Frequency")
}
# Reset layout
par(mfrow = c(1, 1))
# Histograms for each sample in phospho_protein_data_pah
pah_columns <- setdiff(names(phospho_protein_data_pah), c("gene_name", "Protein", "Unique.identifier"))
par(mfrow = c(2, 2)) # Set layout for 2x2 plots
for (col in pah_columns) {
  hist(phospho_protein_data_pah[[col]],
       breaks = 50,
       col = "red",
       main = paste("Histogram - PAH:", col),
       xlab = "Normalized Value",
       ylab = "Frequency")
}
# Reset layout
par(mfrow = c(1, 1))
# Phospho-protein combining  -------------------------------------------

#combining 
phosphosite_control <- list(groupA = phospho_protein_data_control)
phosphosite_pah <- list(groupB = phospho_protein_data_pah)

phosphosite_data <-  c(phosphosite_control, phosphosite_pah)

phosphosite_data$groupA[1:3, 1:7]
phosphosite_data$groupB[1:3, 1:7]

saveRDS(phosphosite_data,
        file = "/Users/swetharose/Desktop/masters/phosphosite_data_final.rds")

# Create Drug_gene_interactions from data ---------------------------------
#Create Drug_gene_interactions from data
protein_data <- readRDS("/Users/swetharose/Desktop/masters/protein_data_final.rds")

dga_interactions <- data.frame( gene_name = protein_data$groupA$gene_name)
dg_interactions <- data.frame( gene_name = protein_data$groupB$gene_name)

drug_gene_interactions <- full_join(dga_interactions, dg_interactions,
                                    by = "gene_name") %>% distinct(gene_name)

drug_gene_interactions$drug_name <- drug_gene_interactions$gene_name
saveRDS(drug_gene_interactions,
        file = "/Users/swetharose/Desktop/masters/drug_gene_interactions_final.rds")

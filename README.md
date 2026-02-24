# CIBERSORT
## Dependencies
```r
library(readr)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(scales)
library(tidyr)
library(biomaRt)
```
## Datasets
### Input
- LM22 matrix
- Gene expression matrix with genes in column titled 'Gene.symbol' and sample as colnames.
- Make sure the gene IDs are hgnc_symbol or external_gene_symbol. Either way it should match the gene names in LM22 matrix
- Make sure gene IDs in both are align
### Output
- Output results from CIBERSORTx webserver

## Pipeline Steps
- Load Datasets

```r
CIBERSORTx_esca_stad_Job10_Results <- read_csv("/home/shameen/Downloads/Objective_2/ESCA_STAD/CIBERSORT/CIBERSORTx_esca_stad_Job10_Results.csv")
UpGI_msi_status <- read_csv("~/Downloads/Objective_2/ESCA_STAD/ESCA_STAD_MSI_Status.csv")
```
- Use samples with p-values <0.05
```r
CIBERSORT_results <- CIBERSORTx_esca_stad_Job10_Results[CIBERSORTx_esca_stad_Job10_Results$`P-value` < 0.05,]
```

- for Relative data i.e fractions/proportions/percentages
```r
# Remove columns [ P-value, Correlation, RMSE]
CIBERSORT_results <- CIBERSORT_results[,-c(24:26)]
# Set sample column as rownames to calculate rowSums
CIBERSORT_results <- column_to_rownames(CIBERSORT_results, var = "Sample")
rowSums(CIBERSORT_results) # This should come as 1 for all samples
```

- Convert back the rownames to col
```r
CIBERSORT_results_rel_plot <- rownames_to_column(CIBERSORT_results, var = "Sample")
```

- Melt to long format
 ```r
long_rel <- reshape2::melt(CIBERSORT_results_rel_plot, id.vars = "Sample", variable.name = "CellType", value.name = "Proportion")
```
- Stacked barplot of relative proportions
 ```r 
ggplot(long_rel, aes(x=Sample, y=Proportion, fill=CellType)) +
  geom_bar(stat="identity") +
  ylab("Relative Proportion") +
  xlab("Sample") +
  theme_minimal() +
  theme(axis.text.x=element_blank(), axis.ticks.x=element_blank()) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1))
```
<img width="1718" height="1015" alt="cellFrac_perSample_esca_stad" src="https://github.com/user-attachments/assets/6988221a-5443-4ccd-9d4a-da5a041fdc3e" />

- For mean proportions for each cell type, aggregated across all samples
```r
summary_rel <- aggregate(Proportion ~ CellType, data=long_rel, mean)

ggplot(summary_rel, aes(x="All Samples", y=Proportion, fill=CellType)) +
  geom_bar(stat="identity", width=0.5) +
  ylab("Mean Relative Proportion") +
  xlab("") +
  theme_minimal() +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1))
```
<img width="775" height="715" alt="cellFrac_MSI_Sample_esca_stad" src="https://github.com/user-attachments/assets/ed7e4d78-a4c1-46bf-a2df-13de6fd1f4c9" />


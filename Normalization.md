# Why normalize?

* removes technical effects and preserves the true biological signal  
* sequencing reflects both the amount of RNA and the gene length, and sequencing depth, etc. 

# Technical Variation versus Biological Variation

**Biological**: condition, treatment, genotype, disease

**Technical**: sequencing depth, batch effects, gene length and GC content biases


# Generating a boxplot example code 

```
library(tidyverse)

# suppose 'mat' is a gene x sample matrix (numeric)
plot_box <- function(mat, main = "", ylab = "log2(counts+1)") {
  df <- as.data.frame(mat)
  df_long <- df |>
    mutate(gene = rownames(df)) |>
    pivot_longer(-gene, names_to = "sample", values_to = "value") |>
    mutate(value = log2(value + 1))

  ggplot(df_long, aes(x = sample, y = value)) +
    geom_boxplot(outlier.size = 0.2) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    labs(title = main, x = "Sample", y = ylab)
}

plot_box(x[,2:ncol(x)])
```   
# Generating Density plot 

```
plot_density <- function(mat, main = "") {
  df <- as.data.frame(mat)
  df_long <- df |>
    mutate(gene = rownames(df)) |>
    pivot_longer(-gene, names_to = "sample", values_to = "value") |>
    mutate(value = log2(value + 1))

  ggplot(df_long, aes(x = value, colour = sample)) +
    geom_density() +
    theme_bw() +
    labs(title = main, x = "log2(counts+1)", y = "Density") +
    guides(colour = "none")
}

plot_density(x[,2:ncol(x)])
```
## Pre-normalization 
<img width="700" height="432" alt="image" src="https://github.com/user-attachments/assets/1321ea1b-7ec0-46a2-b5c1-49d23c3e18df" />

<img width="700" height="432" alt="image" src="https://github.com/user-attachments/assets/f0248e44-4b9a-467f-acdb-f6428839b730" />

# 1. Scaling by Library size 

**Simple approach**: Divide sample by reads

## CPM 

Counts per million normalize for library size only 

## TPM

normalize for gene length, then library size. FPKM/RPKM - similiar but one uses reads and the other fragments. normalizes for gene length and library size at the same time. **TPM is preferred**

## Distribution-based normalization 

**Quantile normalization**: forces matching sample distributions and is common in microarray data 

## Composition-aware methods

# TMM
computes scaling factors to adjust effective library sizes.

# RLE / size factors 
median of ratios approach 

## TMM code 

```
library(edgeR)

dge <- DGEList(counts = counts)
dge <- calcNormFactors(dge, method = "TMM")
logcpm <- cpm(dge, log = TRUE, prior.count = 1)
```

## RLE code

```
library(DESeq2)

dds <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = ~ condition)
dds <- estimateSizeFactors(dds)

norm_counts <- counts(dds, normalized = TRUE)
```

# CPM

Package from edgeR: cpm()

<img width="700" height="432" alt="image" src="https://github.com/user-attachments/assets/64aa3a0f-5d32-4e91-bf1e-c07776e496c1" />



<img width="700" height="432" alt="image" src="https://github.com/user-attachments/assets/7e68139e-2d5e-4eac-91a9-c329e53837c6" />

much quieter 

# Filter lowly expressed genes

```
to_remove <- edgeR::filterByExpr(x_cpm,min.count = 3)
x_cpm_filtered <- x_cpm[to_remove,] 
```

<img width="1344" height="960" alt="image" src="https://github.com/user-attachments/assets/10a81d11-17d1-49cb-ae45-1e37c1fb6a7b" />



<img width="700" height="432" alt="image" src="https://github.com/user-attachments/assets/131a6a54-4069-4777-ba30-4ffdb252ab17" />

not mostly zeros!


# Incorporatong a Design matrix !

example code by cell type 
```
#design matrix - 
samples <- colnames(x)[2:ncol(x)]
patient  <- unlist(lapply(samples,FUN = function(x){unlist(strsplit(x,split = "_"))[2]}))       
celltype <- unlist(lapply(samples,FUN = function(x){unlist(strsplit(x,split = "_"))[3]}))     
sample_data <- data.frame(samples, patient, celltype)


design <- model.matrix(~ 0 + celltype,data = sample_data)
rownames(design) <- sample_data$samples
colnames(design) <- paste0("celltype", levels(factor(celltype)))
design
```
then filter by design 

```
to_remove_withdesign <- edgeR::filterByExpr(x_cpm,
                                            min.count = 3,
                                            design = design)
x_cpm_filtered_withdesign <- x_cpm[to_remove_withdesign,]

colnames(x_cpm_filtered_withdesign ) <- paste(sample_data$celltype,
                                              1:nrow(sample_data),sep = "_")

plot_box(x_cpm_filtered_withdesign,
         main = "CPM filtered out lowly expressed - \n - with design matrix")
```
<img width="1344" height="960" alt="image" src="https://github.com/user-attachments/assets/1f89e273-ceff-4d33-a4c7-b25af777f7ab" />

<img width="1344" height="960" alt="image" src="https://github.com/user-attachments/assets/63226748-9027-4824-999d-018bb96c8ab7" />

# TMM example code 

```
library(edgeR)

dge <- DGEList(counts = x[,2:ncol(x)])
dge_filtered <- dge[filterByExpr(dge),]
dge_filtered  <- calcNormFactors(dge_filtered , method = "TMM")
norm_cpm <- cpm(dge_filtered , log = FALSE, prior.count = 1)

plot_box(norm_cpm)
```

<img width="1344" height="960" alt="image" src="https://github.com/user-attachments/assets/9f356d0c-f79a-4710-99ac-41dced4267cc" />
<img width="1344" height="960" alt="image" src="https://github.com/user-attachments/assets/816ccadc-a2b8-44c2-b679-95d08c5937f2" />

# Distribution in 2d space 
```
y <- dge_filtered

plotMDS(y, top = 500, labels = colnames(y), 
       col = as.integer(y$samples$group))
legend("topright", legend = levels(y$samples$group),
       col = seq_along(levels(y$samples$group)), pch = 16, bty = "n")
```
<img width="1344" height="960" alt="image" src="https://github.com/user-attachments/assets/93284140-07fc-49a5-a3f4-d4da54bc00e4" />

Then incorporate into process 

```
dge <- DGEList(counts = x[,2:ncol(x)],group = sample_data$celltype)
dge_filtered <- dge[filterByExpr(dge),]
dge_filtered  <- calcNormFactors(dge_filtered , method = "TMM")
norm_cpm <- cpm(dge_filtered , log = FALSE, prior.count = 1)

plot_box(norm_cpm)
```
<img width="1344" height="960" alt="image" src="https://github.com/user-attachments/assets/bcac6676-c359-4cfa-8df0-03760ae8fd3e" />

<img width="1344" height="960" alt="image" src="https://github.com/user-attachments/assets/5faa98a3-4fd3-4702-b227-4e6372dd8b3a" />

```
y <- dge_filtered

plotMDS(y, top = 500, labels = sample_data$celltype,#colnames(y), 
       col = as.integer(y$samples$group))
legend("topright", legend = levels(y$samples$group),
       col = seq_along(levels(y$samples$group)), pch = 16, bty = "n")
```

<img width="1344" height="960" alt="image" src="https://github.com/user-attachments/assets/ecc125f5-770c-4e87-8560-99afc12b2c34" />



# RLE normalization

```
library(DESeq2)

counts <- x[,2:ncol(x)]

keep <- rowSums(counts >= 10) >= 2
counts_filtered <- counts[keep, ]

dds <- DESeqDataSetFromMatrix(countData = counts_filtered, 
                              colData = sample_data,
                              design = design)
dds <- estimateSizeFactors(dds)

norm_counts <- counts(dds, normalized = TRUE)

plot_box(norm_counts)
```
<img width="1344" height="960" alt="image" src="https://github.com/user-attachments/assets/c2a3a805-120c-46f1-b4c3-3930ced37acc" />
<img width="1344" height="960" alt="image" src="https://github.com/user-attachments/assets/a078e6a5-8705-4945-8cfc-8ee3c43d47e7" />

# Exercise 1

```
Exercise 1

```{r}
library(readr)
library(readr)

safe_read <- function(file) {
  # First attempt: read as TSV
  df <- tryCatch(
    readr::read_tsv(file, show_col_types = FALSE),
    error = function(e) NULL   # catch fatal errors
  )
  
  # If read_tsv failed entirely:
  if (is.null(df)) {
    message("TSV read failed — reading as space-delimited file instead.")
    return(readr::read_table(file, show_col_types = FALSE))
  }
  
  # If read_tsv returned but with parsing issues:
  probs <- problems(df)
  if (nrow(probs) > 0) {
    message("Parsing issues detected in TSV — reading as space-delimited file instead.")
    return(readr::read_table(file, show_col_types = FALSE))
  }
  
  # If everything was fine:
  return(df)
}

x <- safe_read(files[1])


kable_head(x[, 1:min(6, ncol(x))], 5, paste(gse,": raw table preview"))
```
Bar plots 
```{r}
# suppose 'mat' is a gene x sample matrix (numeric)
plot_box <- function(mat, main = "", ylab = "log2(counts+1)") {
  df <- as.data.frame(mat)
  df_long <- df |>
    mutate(gene = rownames(df)) |>
    pivot_longer(-gene, names_to = "sample", values_to = "value") |>
    mutate(value = log2(value + 1))

  ggplot(df_long, aes(x = sample, y = value)) +
    geom_boxplot(outlier.size = 0.2) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    labs(title = main, x = "Sample", y = ylab)
}

plot_box(x[,2:ncol(x)])


plot_density <- function(mat, main = "") {
  df <- as.data.frame(mat)
  df_long <- df |>
    mutate(gene = rownames(df)) |>
    pivot_longer(-gene, names_to = "sample", values_to = "value") |>
    mutate(value = log2(value + 1))

  ggplot(df_long, aes(x = value, colour = sample)) +
    geom_density() +
    theme_bw() +
    labs(title = main, x = "log2(counts+1)", y = "Density") +
    guides(colour = "none")
}

plot_density(x[,2:ncol(x)])

```
```{r}
samples <- colnames(x)[2:length(colnames(x))]

type <- gsub("[0-9]", "", samples)

sample_data <- data.frame(samples, type)

design <- model.matrix(~ 0 + type,data = sample_data)
rownames(design) <- sample_data$samples
colnames(design) <- paste0("type", levels(factor(type)))
design

group <- colnames(design)[max.col(design)]
names(group) <- rownames(design)

df_long <- as.data.frame(x[, 2:ncol(x)]) |>
  mutate(gene = rownames(x)) |>
  pivot_longer(-gene, names_to = "sample", values_to = "value") |>
  mutate(
    value = log2(value + 1),
    group = group[sample]
  )

ggplot(df_long, aes(x = sample, y = value, fill = group)) +
  geom_boxplot(outlier.size = 0.2) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  labs(
    title = "Raw counts distribution",
    x = "Sample",
    y = "log2(counts + 1)",
    fill = "Design variable"
  )

group <- colnames(design)[max.col(design)]
names(group) <- rownames(design)

df_long <- as.data.frame(x[, 2:ncol(x)]) |>
  mutate(gene = rownames(x)) |>
  pivot_longer(-gene, names_to = "sample", values_to = "value") |>
  mutate(
    value = log2(value + 1),
    group = group[sample]
  )

ggplot(df_long, aes(x = value, group = sample, colour = group)) +
  geom_density() +
  theme_bw() +
  labs(
    title = "Raw counts density",
    x = "log2(counts + 1)",
    y = "Density",
    colour = "Design variable"
  )

```
filter
```{r}
counts <- as.matrix(x[, 2:ncol(x)])
rownames(counts) <- x[[1]]

keep <- rowSums(counts >= 10) >= 2
counts_filt <- counts[keep, ]

df_long_filt <- as.data.frame(counts_filt) |>
  mutate(gene = rownames(counts_filt)) |>
  pivot_longer(-gene, names_to = "sample", values_to = "value") |>
  mutate(
    value = log2(value + 1),
    group = group[sample]
  )

ggplot(df_long_filt, aes(x = sample, y = value, fill = group)) +
  geom_boxplot(outlier.size = 0.2) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  labs(
    title = "Filtered counts distribution",
    x = "Sample",
    y = "log2(counts + 1)",
    fill = "Design variable"
  )

ggplot(df_long_filt, aes(x = value, colour = group)) +
  geom_density() +
  theme_bw() +
  labs(
    title = "Filtered counts density",
    x = "log2(counts + 1)",
    y = "Density",
    colour = "Design variable"
  )

```


same Idea for exercise 2

# Exercise 2

Exercise 2

```{r}
library(readr)
library(readr)

gse <- "GSE122380"

source("./supp_functions.R")
fetch_geo_supp(gse = gse)

path <- file.path("data", gse)
files <- list.files(path, pattern = "\\.txt.gz$|\\.tsv.gz$|\\.csv.gz$", 
                    full.names = TRUE, recursive = TRUE)


safe_read <- function(file) {
  # First attempt: read as TSV
  df <- tryCatch(
    readr::read_tsv(file, show_col_types = FALSE),
    error = function(e) NULL   # catch fatal errors
  )
  
  # If read_tsv failed entirely:
  if (is.null(df)) {
    message("TSV read failed — reading as space-delimited file instead.")
    return(readr::read_table(file, show_col_types = FALSE))
  }
  
  # If read_tsv returned but with parsing issues:
  probs <- problems(df)
  if (nrow(probs) > 0) {
    message("Parsing issues detected in TSV — reading as space-delimited file instead.")
    return(readr::read_table(file, show_col_types = FALSE))
  }
  
  # If everything was fine:
  return(df)
}

x <- safe_read(files[1])


kable_head(x[, 1:min(6, ncol(x))], 5, paste(gse,": raw table preview"))
```

Design 
```{r}

#design matrix - 
samples <- colnames(x)[2:ncol(x)]
type <- unlist(lapply(samples,FUN = function(x){unlist(strsplit(x,split = "_"))[1]}))     
sample_data <- data.frame(samples, type)


design <- model.matrix(~ 0 + type,data = sample_data)
rownames(design) <- sample_data$samples
colnames(design) <- paste0("type", levels(factor(type)))
design
```

```{r}
# suppose 'mat' is a gene x sample matrix (numeric)
plot_box <- function(mat, main = "", ylab = "log2(counts+1)") {
  df <- as.data.frame(mat)
  df_long <- df |>
    mutate(gene = rownames(df)) |>
    pivot_longer(-gene, names_to = "sample", values_to = "value") |>
    mutate(value = log2(value + 1))

  ggplot(df_long, aes(x = sample, y = value)) +
    geom_boxplot(outlier.size = 0.2) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    labs(title = main, x = "Sample", y = ylab)
}

plot_box(x[,2:ncol(x)])


plot_density <- function(mat, main = "") {
  df <- as.data.frame(mat)
  df_long <- df |>
    mutate(gene = rownames(df)) |>
    pivot_longer(-gene, names_to = "sample", values_to = "value") |>
    mutate(value = log2(value + 1))

  ggplot(df_long, aes(x = value, colour = sample)) +
    geom_density() +
    theme_bw() +
    labs(title = main, x = "log2(counts+1)", y = "Density") +
    guides(colour = "none")
}

plot_density(x[,2:ncol(x)])

```

```{r}
group <- colnames(design)[max.col(design)]
names(group) <- rownames(design)

df_long <- as.data.frame(x[, 2:ncol(x)]) |>
  mutate(gene = rownames(x)) |>
  pivot_longer(-gene, names_to = "sample", values_to = "value") |>
  mutate(
    value = log2(value + 1),
    group = group[sample]
  )

ggplot(df_long, aes(x = sample, y = value, fill = group)) +
  geom_boxplot(outlier.size = 0.2) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  labs(
    title = "Raw counts distribution",
    x = "Sample",
    y = "log2(counts + 1)",
    fill = "Design variable"
  )

group <- colnames(design)[max.col(design)]
names(group) <- rownames(design)

df_long <- as.data.frame(x[, 2:ncol(x)]) |>
  mutate(gene = rownames(x)) |>
  pivot_longer(-gene, names_to = "sample", values_to = "value") |>
  mutate(
    value = log2(value + 1),
    group = group[sample]
  )

ggplot(df_long, aes(x = value, group = sample, colour = group)) +
  geom_density() +
  theme_bw() +
  labs(
    title = "Raw counts density",
    x = "log2(counts + 1)",
    y = "Density",
    colour = "Design variable"
  )
```

```{r}
counts <- as.matrix(x[, 2:ncol(x)])
rownames(counts) <- x[[1]]

keep <- rowSums(counts >= 10) >= 2
counts_filt <- counts[keep, ]

df_long_filt <- as.data.frame(counts_filt) |>
  mutate(gene = rownames(counts_filt)) |>
  pivot_longer(-gene, names_to = "sample", values_to = "value") |>
  mutate(
    value = log2(value + 1),
    group = group[sample]
  )

ggplot(df_long_filt, aes(x = sample, y = value, fill = group)) +
  geom_boxplot(outlier.size = 0.2) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  labs(
    title = "Filtered counts distribution",
    x = "Sample",
    y = "log2(counts + 1)",
    fill = "Design variable"
  )

ggplot(df_long_filt, aes(x = value, colour = group)) +
  geom_density() +
  theme_bw() +
  labs(
    title = "Filtered counts density",
    x = "log2(counts + 1)",
    y = "Density",
    colour = "Design variable"
  )

```

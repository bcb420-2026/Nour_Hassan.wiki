# EdgeR quasi-likelihood pipeline 

```
obj <- readRDS("data/d1_qc_objects.rds")
dge_f <- obj$dge_f
meta <- obj$meta
mappings <- obj$mappings

design <- obj$design

# Contrasts
contr <- makeContrasts(
  `3CTG_vs_NT` = treatment3CTG - treatmentNT,
  `20CTG_vs_NT` = treatment20CTG - treatmentNT,
  `20CTG_vs_3CTG` = treatment20CTG - treatment3CTG,
  levels = design
)

# Estimate dispersion and fit QL model
edge <- edgeR::estimateDisp(dge_f, design)
fit <- edgeR::glmQLFit(edge, design)
```

Test between groups 

```
qlf_3_vs_nt <- edgeR::glmQLFTest(fit, contrast = contr[, "3CTG_vs_NT"])
qlf_20_vs_nt <- edgeR::glmQLFTest(fit, contrast = contr[, "20CTG_vs_NT"])

edgeR::topTags(qlf_20_vs_nt)

qlf_20_vs_3 <- edgeR::glmQLFTest(fit, contrast = contr[, "20CTG_vs_3CTG"])

edgeR::topTags(qlf_20_vs_3)
```

## Extract full results 

```
tab_3_vs_nt <- edgeR::topTags(qlf_3_vs_nt, n = Inf)$table %>% rownames_to_column("ensembl")
tab_20_vs_nt <- edgeR::topTags(qlf_20_vs_nt, n = Inf)$table %>% rownames_to_column("ensembl")
tab_20_vs_3 <- edgeR::topTags(qlf_20_vs_3, n = Inf)$table %>% rownames_to_column("ensembl")

head(tab_20_vs_nt)
```

## Top genes and FDR 

```
top_n <- 50  # change to 25/100 as desired

top_hits_tbl <- tab_20_vs_nt_annot %>%
  arrange(FDR, PValue) %>%
  slice_head(n = top_n)

# Ensembl IDs for subsetting the matrix
top_hits_ensembl <- top_hits_tbl$ensembl

# Row labels we want to show on the heatmap
top_hits_labels <- top_hits_tbl$display_name

head(top_hits_tbl[, c("ensembl","display_name","logFC","FDR")])
```

# DEseq2

On count data 
```
obj <- readRDS("data/d1_qc_objects.rds")
dge_f <- obj$dge_f
meta <- obj$meta

library(DESeq2)

count_mat <- dge_f$counts
storage.mode(count_mat) <- "integer"
stopifnot(all(colnames(count_mat) == meta$sample))

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = as.data.frame(meta),
  design = ~ cellline + treatment
)

dds <- DESeq(dds)
```
## Results 

```
res_20_vs_nt <- results(dds, contrast = c("treatment", "20CTG", "NT"))
res_3_vs_nt <- results(dds, contrast = c("treatment", "3CTG", "NT"))
res_20_vs_3 <- results(dds, contrast = c("treatment", "20CTG", "3CTG"))

summary(res_20_vs_nt)
```
# What is it?

Data uses stable ids : Ensmble gene ids 
Down stream tools: want gene symbols (ex. HGNC)

# Fetching GSE's 

```{r, echo=FALSE, warning=FALSE, message=FALSE}
library(GEOquery)

fetch_geo_supp <- function(gse, destdir = "data") {
  dir.create(destdir, showWarnings = FALSE, recursive = TRUE)
  GEOquery::getGEOSuppFiles(GEO = gse, baseDir = destdir, makeDirectory = TRUE)
  invisible(file.path(destdir, gse))
}

fetch_geo_supp(gse = "GSE233947")
fetch_geo_supp(gse = "GSE119732")
```

{r, echo=FALSE, warning=FALSE, message=FALSE} -> allows me to hide the messages and such i would get downloading which will matter for A1 

** Note that this is professor Isserlin's code **

# Why Id's can get messy 

* Version suffixes: Ensembl IDs can appear as ENSG... .7 and often must be stripped.
* One-to-many mappings: a stable ID may map to multiple symbols (aliases/synonyms).
* Annotation drift: mappings depend on genome build and Ensembl/HGNC releases.

So to naviagte this: keep the stable ids but add symbols as annotations 

# Biomart

```
listmarts()
```
This reveals the available marts. We can optionally pin by archive:

```
listEnsemblArchives() #[1:10,]#
# Example: pin to Ensembl 114

ensembl <- useEnsembl(
  biomart = "ensembl",
  version = 114
)
```
otw simply use: ensembl <- useMart("ensembl")

## listing datasets and selecting human 

```
datasets <- listDatasets(ensembl)

# filter for human
human <- datasets[grep(datasets$dataset, pattern = "hsapiens"), ]
human
ensembl <- useDataset("hsapiens_gene_ensembl", mart = ensembl)

```

# Finding the correct input ID type 

```
all_filters <- listFilters(ensembl)
dim(all_filters)
# search for Ensembl gene filters
all_filters[grep(all_filters$name, pattern = "ensembl_gene"), ] #ensembl_gene ids 
```

# Identify the correct attributes 
```
all_attr <- listAttributes(ensembl)
all_attr[1:10,]
# search for HGNC
searchAttributes(ensembl, "hgnc") # common attributes: ensembl_gene_id hgnc_symbol
```

# Then strip version suffix

```
strip_ensembl_version <- function(x) sub("\\..*$", "", x)
ids <- c("ENSG00000141510.17", "ENSG00000157764.2")
ids_clean <- strip_ensembl_version(ids)
ids_clean
```
# Finally getting the Map

```
map <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = ids_clean,
  mart = ensembl
)
map
```
## Recommend cacheing this next 

```
cache_file <- "id_conversion.rds"

if (file.exists(cache_file)) {
  map <- readRDS(cache_file)
} else {
  map <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ids_clean,
    mart = ensembl
  )
  saveRDS(map, cache_file)
}
```
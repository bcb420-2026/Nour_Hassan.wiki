# Using Bookdown 
1. Change directory to using_geometadb
2. Run Docker container
3. bookdown::render_book(".") (after setwd("projects"))
4. html found in docs/index.html

# GEO Datatypes 

GSE - series: links related samples and describes the study; may include archives of raw/processed files 

GSM - Sample: per sample description and data (each belongs to one platform GPL)

GPL - Platform: array/sequencer description (multiple GSMs can map to a GPL)

GDS - Dataset: curated collections of comparable samples on the same platform with uniform processing 

# Explore tables and Fields 

## 1. Install packages 

```
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
if (!requireNamespace("GEOmetadb", quietly = TRUE))
  BiocManager::install("GEOmetadb")
if (!requireNamespace("DBI", quietly = TRUE))
  install.packages("DBI")
if (!requireNamespace("RSQLite", quietly = TRUE))
  install.packages("RSQLite")
if (!requireNamespace("dplyr", quietly = TRUE))
  install.packages("dplyr")
if (!requireNamespace("ggplot2", quietly = TRUE))
  install.packages("ggplot2")
```

## 2. Get the SQLite database 

1. use the library(GEOmetadb)

2. get SQL file

        ``` 
        if (!file.exists('GEOmetadb.sqlite')) getSQLiteFile()
        ``` 

can check file info:
 ```
 file.info('GEOmetadb.sqlite')
 ```

# 3. Connect to the Database 

1. library (DBI)
2. library(RSQLite)
3. Create a variable for the connection:

```
con <- dbConnect(SQLite(), 'GEOmetadb.sqlite')
```

4. explore tables: dbListTables(con)
5. explore fields: dbListFields(con, 'gse')

# 4. Exploring Platforms (GPL)

1. Counting the number of platforms 

```
num_platforms <- dbGetQuery(con, 'select count(*) as n from gpl')
num_platforms
```
25880 platforms 

2. distinct technology 

```
uniq_tech <- dbGetQuery(con, 'select distinct technology from gpl')
NROW(uniq_tech)
```
 18 unique technologies 

3. Distribution:
<img width="1336" height="856" alt="image" src="https://github.com/user-attachments/assets/f32b2864-7475-4463-9ddb-b11d28e74c51" />

4. Then restrict to human 

```
num_uniq_tech_human <- dbGetQuery(con, "select technology, count(*) as Num_Platforms from gpl where organism = 'Homo sapiens' group by technology order by Num_Platforms desc")
num_uniq_tech_contain_human <- dbGetQuery(con, "select technology, count(*) as Num_Platforms from gpl where organism like '%Homo sapiens%' group by technology order by Num_Platforms desc")

library(dplyr)
uniq_tech_all <- bind_rows(
  transform(num_uniq_tech_human, type = 'human only'),
  transform(num_uniq_tech_contain_human, type = 'contains human'),
  transform(num_uniq_tech, type = 'All species')
)

ggplot(uniq_tech_all, aes(technology, Num_Platforms, fill = type)) +
  geom_col(position = 'dodge') + coord_flip() +
  theme(legend.position = 'bottom') +
  ggtitle('Platforms that contain human vs human only')
```

<img width="1368" height="894" alt="image" src="https://github.com/user-attachments/assets/9e05bffc-d8aa-44ae-8a21-f9fa28fe462a" />

# Finding Datasets of Interest 

1. RNA-seq series by platform tech 
```
sql <- paste(
  "SELECT DISTINCT gse.title, gse.gse, gpl.title",
  "FROM gse JOIN gse_gpl ON gse_gpl.gse = gse.gse",
  "JOIN gpl ON gse_gpl.gpl = gpl.gpl",
  "WHERE gpl.technology = 'high-throughput sequencing'"
)
rs <- dbGetQuery(con, sql)
dim(rs)
```
*sql commands 

Then add organism and recency filter (this is the last ~3 years) 
then a keyword as well 

```
sql <- paste(
  "SELECT DISTINCT gse.title, gse.gse, gpl.title, gse.submission_date",
  "FROM gse JOIN gse_gpl ON gse_gpl.gse = gse.gse",
  "JOIN gpl ON gse_gpl.gpl = gpl.gpl",
  "WHERE gse.submission_date > '2022-01-01' AND",
  "gse.title LIKE '%ovarian%' AND",
  "gpl.organism LIKE '%Homo sapiens%' AND",
  "gpl.technology LIKE '%high-throughput seq%'"
)
rs <- dbGetQuery(con, sql)
dim(rs)
head(rs[, c('gse','title')])
```
Greatly decreases the potential datasets we may want to use!

Then add a heuristic that requires a counts-like supplementary file 

```
sql <- paste(
  "SELECT DISTINCT gse.title, gse.gse, gpl.title, gse.submission_date, gse.supplementary_file",
  "FROM gse JOIN gse_gpl ON gse_gpl.gse = gse.gse",
  "JOIN gpl ON gse_gpl.gpl = gpl.gpl",
  "WHERE gse.submission_date > '2022-01-01' AND",
  "gse.title LIKE '%ovarian%' AND",
  "gpl.organism LIKE '%Homo sapiens%' AND",
  "gpl.technology LIKE '%high-throughput sequencing%'",
  "ORDER BY gse.submission_date DESC"
)
rs <- dbGetQuery(con, sql)
counts_files <- rs$supplementary_file[grep("count|cnt", rs$supplementary_file, ignore.case = TRUE)]
series_of_interest <- rs$gse[grep("count|cnt", rs$supplementary_file, ignore.case = TRUE)]
# Preview filenames
shortened <- unlist(lapply(counts_files, function(x){
  x <- unlist(strsplit(x, ";"))
  x <- x[grep("count|cnt|txt|csv|xlsx", x, ignore.case = TRUE)]
  tail(unlist(strsplit(x, "/")), n = 1)
}))
head(shortened, 10)

```
Then require a minimum number of samples per series (example show for greater than 6) 

```
num_series <- dbGetQuery(con, paste(
  "select * from gsm where series_id in ('",
  paste(series_of_interest, collapse = "','"), "')", sep = ""))

gse.count <- as.data.frame(table(num_series$series_id))
subset(gse.count, Freq > 6)
```

# Inspecting specific GEO series 

1. GSE201427

Data type: Expression profiling (RNA-seq by high-throughput sequencing 
Illumina HiSeq 4000 (checked on GEO directly)

```
dbGetQuery(con, "
  SELECT gse, type
  FROM gse
  WHERE gse = 'GSE201427';
")

```

Disease/model 

```
dbGetQuery(con, "
  SELECT title, summary
  FROM gse
  WHERE gse = 'GSE201427';
")
```
Human primary patient cells and in a mouse model of PDAC

Number of samples: 8

```
dbGetQuery(con, "
SELECT COUNT(DISTINCT gsm) AS num_samples
FROM gse_gsm
WHERE gse = 'GSE201427';
")
```

How many controls and how many diseases: 8 disease

```
dbGetQuery(con, "
SELECT gsm, title, source_name_ch1, characteristics_ch1
FROM gse_gsm
JOIN gsm USING (gsm)
WHERE gse = 'GSE201427'
LIMIT 10;
")
```
2. “GSE166530”

Data type: Expression profiling by high-throughput sequencing Illumina NovaSeq 6000

Disease/model: Sars Cov2 Homo sapiens

How many Samples: 41 raw counts matrix plus normalized matrices

Composition: 5 controls, 36 disease

3. GSE162183

Data type: Expression profiling by high throughput sequencing Illumina NovaSeq 6000 single cell

Disease/model:  human psoriasis

How many samples: 6 

Composition: 3 control and 3 disease

4. GSE186458

Data type: DNA Methylation profiling by high throughput sequencingIllumina NovaSeq 6000 

Disease/model: Adipocytesa and many different cell typesHomo sapiens

Number of Samples: 253

Composition: different cell types

 

GSE264108 Not available because its not available in our sqlfile of the matadbb which suggests that the data may not be publicly available 




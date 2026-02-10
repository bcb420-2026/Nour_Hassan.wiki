

# Dataset selection 

I selected the Bulk RNA-seq dataset from: 

_You C, Park J, Jang JY, Noh J, et al. Single-Nucleus Multi-Omics Reveals Hypoxia-Driven Angiogenic Programs and Their Epigenetic Control in Sinonasal Squamous Cell Carcinoma. Adv Sci (Weinh) 2026 Jan 7;:e10302. PMID: 41498635_

Geo accession number: [GSE298563](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298563)

## Why is the dataset of interest to you?

My current BCB430 research project is focused on cancer genomics. While my project is not focused on carcinoma, but rather on medulloblastoma, I want to continue exploring cancer genomics. This particular dataset consists of bulk RNA-seq data, which was recommended by Professor Isserlin and has two conditions to compare: normoxia and hypoxia. The number of samples (6) is small enough that I am confident my system can handle it, but each condition still has at least 3 replicates.

## What are the control and test conditions of the dataset? How many samples are in each of the conditions of your dataset?

The control condition is tissue samples experiencing a normal level of oxygen (normoxia), and the test condition is tissues with low levels of oxygen (hypoxia). There are three normoxic control samples and 3 hypoxia test samples.

**Keywords used for search**: Cancer Homosapien Bulk

# Paper Notes for intro on dataset

* **Paper title**: Single-Nucleus Multi-Omics Reveals Hypoxia-Driven Angiogenic Programs and Their Epigenetic Control in Sinonasal Squamous Cell Carcinoma

* **Intention**: Sinonasal Squamous Cell Carcinoma (SNSCC) is a rare malignancy, so its molecular drivers are poorly understood. Therefore, the study integrated Bulk RNA-seq data (a dataset that I will be exploring) and single-nucleus multiomic analysis. One of the populations of the malignant compartment of the cancer, TC1, takes advantage of a hypoxia-driven angiogenic program, so the paper is exploring the drivers of this particular program.

* **Preparation of samples**: RPMI 2650 (SNSCC cell line) was cultured initially in normoxic conditions (37 degrees Celsisus, 5% CO2 in a humidified atmosphere) then the normoxic condition samples were exposed for an additional 24 hours to this same state while the hypoxic samples were exposed to a hypoxic chamber (Astec) with a maintained humidified atmosphere of 1% oxygen and 5% CO2 at 37 degrees celsius for 24 hours. 

* **Sequencing platform**: Illumina NovaSeq 6000 and aligned hg38 reference genome. 

# Identfier Mapping 

Many genes are mapped to HGNC symbols already, but some still have the NCBI identifier. I will try mapping those ones as well. Since they are not an ensemble identifier, I installed the package org.Hs.eg.db package. 


Some IDs are discontinued or lack an official symbol, so mapping is difficult will keep them unmapped. The rest were properly mapped. 

# Assesing Dataset 

1. Library size per sample?
> * check CV with conditions and across samples
> * generate barplot to visualize this 


2. sample correlation and clustering. 
> * generated heat map with dendogram 

# Normalization 
Learned via inclass exercise: [Normalization](https://github.com/bcb420-2026/Nour_Hassan/wiki/Normalization)
First filtered low expression out.

## Which Normalization technique should I use?

* Covariation is small 
* distributions fairly match up 

"assumption that the majority of them are not DE" -> TMM [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC2864565/)

# Differential Gene Expression Analysis 
Learned via in-class exercise: [DGE](https://github.com/bcb420-2026/Nour_Hassan/wiki/Differential-Expression)

DEseq2 <- matches paper for reproducibility and is more conservative than edgeR (good since I have few replicates

Heatmap for clearer view of top 20 

MA plot to meet requirements. 


# Wrap up 

Added citations in apa and linked quetsions to sections 

Need to modify MA plot -> make it more publication ready and add reference

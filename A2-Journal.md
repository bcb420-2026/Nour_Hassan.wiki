# Thresholded over-representation analysis

## Which method did you choose and why?

I chose g:Profiler for the enrichment analysis because it checks the gene list against multiple databases such as KEGG, WikiPathways, and Gene Ontology. This allows me to identify enriched pathways across several well-curated sources rather than relying on a single database. Using multiple databases helps produce a more well-annotated and comprehensive list of pathways associated with the gene set.



g:profiler results were downloaded csv with intersection and padj data 

## Do the over-representation results support conclusions or mechanism discussed in the original paper?

There is a clear hypoxia response, which is the original paper's central claim. You et al. identified TC1 as a hypoxic malignant subpopulation  with activated hypoxia and glycolysis signatures which is confirmed by the above driver terms. Moreover, the paper also stipulates how TC1 hypoxic cells secrete ADM, MIF, and VEGFA to activate endothelial tip cells promoting angiogenesis. One of the driver terms above included circulatory system development and tube development and VEGFA is also in the DEG gene list.

## Other Papers

Miar et al. (2020) provides supporting evidence for both the upregulated and downregulated enrichment results. The study confirms that HIF-1α directly drives transcription of glycolytic genes under hypoxia — including PDK1, PGK1, P4HA1, and NDRG1, several of which appear in my upregulated gene list. Additionally, the paper demonstrates that hypoxia causes a 42–65% decrease in total RNA transcription after 24–48 hours, which helps explain why my downregulated gene set of 92 genes returned only 2 driver terms, hypoxic transcriptional suppression is broad and diffused rather than coordinated around a single pathway, making it harder to detect enrichment. This also supports the conclusion that running the upregulated and downregulated sets separately is more informative, as the downregulated signal would be further diluted in a combined analysis. Finally, Miar et al. show that hypoxia decreases chromatin accessibility at STAT1 and IRF3 motifs, consistent with the finding in You et al. that AP-1 transcription factors (FOSL2, JUNB) gain accessibility in hypoxic tumor cells, which may explain the large TF enrichment cluster observed in my upregulated Manhattan plot.

## What method did you use? What genesets did you use? Make sure to specify versions and cite your methods. (non-thresholded) \

I will be using GSEA for non-thresholded gene set enrichment analysis as it uses the full ranked gene list so that all genes contrubute to enrichment scores which makes it better suited for detetcing broad, diffused transcriptional suppression. I used the Bader's lab March 2nd, 2026 human gene-set. 

to create rank file 

```
# Create ranked list using DESeq2 Wald statistic
rnk <- res_tbl %>%
  filter(!is.na(stat)) %>%          # remove genes with NA stat
  arrange(desc(stat)) %>%           # rank from most up to most down
  dplyr::select(gene, stat)         # keep only gene name and stat

# Write to .rnk file
write.table(rnk, 
            file = "hypoxia_vs_normoxia.rnk",
            sep = "\t",
            row.names = FALSE,  
            col.names = FALSE,
            quote = FALSE)
```

Having trouble with March 2nd, 2026 geneset from bader lab will pivot to sept 1., 2025. 
 
Using wald statistic becuase -> https://www.biostars.org/p/9608060/#:~:text=In%20general%2C%20P%2Dvalues%20are,value*sign(log2FolcChage)%20.

Arranged map to work well for figures.





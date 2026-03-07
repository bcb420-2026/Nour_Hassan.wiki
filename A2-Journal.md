# Thresholded over-representation analysis

## 1. Which method did you choose and why?

I chose g:Profiler for the enrichment analysis because it checks the gene list against multiple databases such as KEGG, WikiPathways, and Gene Ontology. This allows me to identify enriched pathways across several well-curated sources rather than relying on a single database. Using multiple databases helps produce a more well-annotated and comprehensive list of pathways associated with the gene set.


## To get list of DE genes:

from A1:

```
sig_res_sorted <- sig_res[order(sig_res$padj),]
write.csv(sig_res_sorted, file = "DE_results_sorted.csv")

```

<img width="7625" height="6738" alt="image" src="https://github.com/user-attachments/assets/131e7d68-caee-424d-8015-88d288014356" />

Profiler results and downloaded csv with intersection and padj data 

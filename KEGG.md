# What sort of data is it? What sort of information does it offer us?
KEGG is a biological pathway and functional annotation database.

It provides:

* Gene–pathway mappings

* Metabolic pathways

* Signaling pathways

* Disease pathways

* Drug interaction pathways

* Molecular interaction networks

* Enzyme classifications

* Ortholog groupings (KO: KEGG Orthology identifiers)

* For genes specifically, KEGG annotates genes by linking them to:

* Biological pathways

* Enzymatic functions

* Molecular networks

* Disease processes

It focuses heavily on systems biology, meaning it shows how genes function within pathways rather than in isolation.

# When and where was it published? Was it published?

KEGG was originally developed by:

* Minoru Kanehisa

* Kanehisa Laboratories

* Kyoto University, Japan

* It was first introduced in:

* Kanehisa & Goto (2000), Nucleic Acids Research

It continues to be described in annual updates in Nucleic Acids Research Database Issue.


# Is this annotation set updated regularly or is it static?

KEGG is regularly updated.

Pathways are continuously curated.

New genomes are added.

KO (KEGG Orthology) assignments are revised.

Disease and drug pathways are expanded.

However, KEGG became a subscription-based resource in 2011, so bulk downloads now require a license.

# Where can I find this data?

Main website:
https://www.kegg.jp/

FTP access (subscription required):
https://www.kegg.jp/kegg/download/

You can browse:

* Pathways: https://www.kegg.jp/kegg/pathway.html

* Genes: https://www.kegg.jp/kegg/genes.html

* KO: https://www.kegg.jp/kegg/ko.html

# How is the data formatted and released?

KEGG provides data in:

* KGML (KEGG Markup Language – XML-based format)

* Flat files

* Tab-delimited files

* REST API access

* Pathway maps (graphical format)

* KGML is commonly used for pathway analysis tools.

* KEGG data can also be accessed programmatically using:

* KEGG REST API

* Bioconductor packages (e.g., KEGGREST)

# What identifiers are associated with these annotations?

* KEGG uses several identifiers:

* KEGG Gene IDs (e.g., hsa:7157)

* KO identifiers (e.g., K04451)

* Enzyme Commission (EC) numbers

* Pathway IDs (e.g., hsa04110)

* Compound IDs (C numbers)

* Drug IDs (D numbers)

* Disease IDs (H numbers)

KEGG gene entries are often cross-referenced to:

* NCBI Gene ID

* Ensembl ID

* UniProt ID

* RefSeq ID

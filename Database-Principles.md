## Key principles of a Database (ACID)

***Atomicity***: a given transaction either completely succeeds or completely fails; nothing should partially change. 

***Consistency***: a transaction should still result in a valid state that obeys the rules of the database. 

***Isolation***: If different users make multiple commands, the final result should appear as if those actions were made sequentially (a command should not overwrite another concurrently 

***Durability***: The system is designed to withstand power outages and other minor disruptions that can commonly occur.

## Database Types 

**Primary**: experimental data (i.e., GenBank, dbEST (expressed sequence tags (mRNA)), PDB (macromolecular structure), PubMed (publications) 

**Secondary**: curate compilations and annotations 
* SwissProt (protein sequences annotated
* refseq (genbank seqs annotated)
* Unigene (EST clusters)
* PDBsum (structure annotations)
* KEGG (pathways curated from articles)
* OMIM (genetic disease overviews)

The boundary between these two examples has become very blended, to be honest



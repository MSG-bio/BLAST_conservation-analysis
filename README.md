# BLAST Conservation Analysis — KRT80 and CADM3-AS1

## Background
This project extends a DESeq2 differential expression analysis of colorectal cancer 
(GSE142279) by investigating the evolutionary conservation of two key differentially 
expressed genes: KRT80 (most upregulated) and CADM3-AS1 (most downregulated).

## Methods
BLAST searches were performed programmatically using Biopython's Bio.Blast module 
against NCBI remote databases. KRT80 was searched using blastp against the nr 
(non-redundant protein) database. CADM3-AS1 was searched using blastn against the 
nt (nucleotide) database. Results were parsed from XML and exported to CSV.

## Results
KRT80 showed extremely high conservation across great apes (>98.5% identity), 
consistent with its role as a structural keratin protein. CADM3-AS1 showed shallower 
conservation, with hits limited to Old World monkeys (~95% identity), consistent 
with the lower sequence constraint typical of long non-coding RNAs.

## Requirements
- Python >= 3.8
- Biopython
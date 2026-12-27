*****This is my first time time using a git hub repository out of curiosity for microbiome research and I executed this over the holiday season utilising support from Gemini nano:) ✩⋆꙳•̩̩͙❅˚🎄*̩̩͙‧͙ ‧͙*̩̩͙❆

Python debugging, and workflow guidance were supported by Gemini (Google). Genome selection, antiSMASH execution, data parsing, and biological interpretation were carried out by the author ***

\# Functional Diversity of the Human Gut Microbiome (CRC vs. Control)



A reproducible R + Python bioinformatics pipeline comparing \*\*taxonomic\*\* vs. \*\*functional (MetaCyc pathway)\*\* diversity in the human gut microbiome using shotgun metagenomic data from the `ZellerG\_2014` cohort (`curatedMetagenomicData`).



\## Biological Question

Does colorectal cancer (CRC) disrupt the gut microbiome equally at the species level and the metabolic pathway level, or does \*\*functional redundancy\*\* buffer community-wide metabolic potential?



\## Pipeline Architecture

```mermaid

flowchart LR

&#x20;   A\[curatedMetagenomicData<br/>ZellerG\_2014] --> B\[01\_fetch\_data.R<br/>Filter \& Export CSV]

&#x20;   B --> C\[02\_diversity\_analysis.R<br/>Bray-Curtis PCoA + PERMANOVA]

&#x20;   B --> D\[03\_functional\_ml.py<br/>Mann-Whitney U + BH FDR<br/>5-Fold CV Random Forest]

&#x20;   C --> E\[01\_tax\_vs\_func\_pcoa.png]

&#x20;   D --> F\[02\_roc\_tax\_vs\_func.png<br/>differential\_pathways.csv]


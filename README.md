# A multi-tissue atlas of regulatory variants for economic traits in Muscovy duck (Cairina moschata)

These scripts are compact examples of the software commands described in
method.

## catalogue

| Directory | Method section | Key software |
| --- | --- | --- |
| `01_wgs_snp/` | Whole-genome sequencing and SNP identification | BWA, GATK, VCFtools, SnpEff |
| `02_rnaseq/` | RNA sequencing and transcript quantification | HISAT2, featureCounts, StringTie, R `hclust`, `Rtsne` |
| `03_phenotype/` | Trait correlations analysis | Spearman correlation, BH-FDR |
| `04_gwas/` | Genome-wide association analysis | PLINK2, GEMMA |
| `05_eqtl/` | Cis-regulatory variant mapping | TMM, PEER, GCTA, tensorQTL, mashr, SuSiE, MESuSiE |
| `06_coloc/` | Colocalization of eQTLs and GWAS loci | coloc `coloc.abf` |
| `07_cms/` | Detection of selection in Jiaji breed | Beagle, selscan, VCFtools, CMS |


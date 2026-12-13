# Schema & Statistical Data Dictionary (`Pan-HERV Reference v1.0`)

## Statistical Definitions

- **Allele Frequencies (`AF_ALL`, `AF_AFR`, `AF_AMR`, `AF_EAS`, `AF_EUR`, `AF_SAS`):** Fraction of called haplotypes carrying `allele1` (`1` = intact/restored ORF, insertion present, or solo-LTR present, as specified in `allele1_def`).
- **Global & Pairwise `F_ST` (`global_Fst`, `max_pairwise_Fst`, `max_Fst_pair`):** Bhatia et al. (2013) unbiased Hudson `F_ST` estimator, computed across superpopulations with `>= 10` called haplotypes and floored at `0.0`. `global_Fst` uses the ratio of mean pairwise numerators to mean pairwise denominators across all 10 superpopulation pairs.
- **Hardy-Weinberg Equilibrium (`HWE_P_autosome`):** Exact autosomal two-sided HWE p-value via the Wigginton, Cutler & Abecasis (2005) algorithm (`chr1`–`chr22` with `>= 20` diploid donors). `NA` on sex chromosomes.
- **1KGP Tag-SNP LD (`best_1kgp_tag_vid`, `tag_r_signed`, `tag_r2_anc_resid`, `tag_r2_AFR`, `tag_r2_EUR`):** Best cis-window (`±250 kb`) variant in the 1000 Genomes Project 30x high-coverage phased panel (`n = 368` overlapping HPRC donors). `tag_r2_anc_resid` controls for superpopulation ancestry confounding. `GOLD` denotes `r²_anc_resid >= 0.80`.
- **Pfam-Verified ATG-ORF Calling (`clean_v2`):** Every coding ORF requires an in-frame `ATG` start codon, Pfam-A HMM domain confirmation (`hmmscan`), removal of flanking host-gene bleed-through (`78,240` records filtered), deduplication of collapsed `hg002v1` records, and exact 5'-truncation reclassification (`389` LINE-1 loci).
- **Solo-LTR Purity (`purity_class`):** Exact present-vs-empty haplotype diff alignment separating verified canonical solo-LTRs (`CANONICAL_SOLO_LTR_HIGH`, `CANONICAL_SOLO_LTR_LIKELY`; `127/217`) from LTR-adjacent VNTRs (`40`), large SVs/proviruses (`32`), short indels (`13`), and complex rearrangements (`5`).
- **Coordinates:** All TSV tables and BED9 intervals use GRCh38 (`start` 0-based/BED-like, `end` 1-based); VCF 4.2 uses standard 1-based `POS` with `INFO/END`.

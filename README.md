# Pan-HERV & Human Retroelement Pangenome Reference (`v1.0`)

A genome-wide, haplotype-resolved population genetic and multi-omic functional reference covering **all human endogenous retroviruses (HERVs), domesticated LTR retrotransposons (`Metaviridae`: `PNMA`/`RTL`/`ARC`/`PEG10`), `LINE-1` (`ORF1`/`ORF2`), and polymorphic solo-LTRs** across **377 donors (754 phased haplotypes)** from Human Pangenome Reference Consortium (HPRC) Release 2 and Release 3 (`Verkko v2.3.2`).

This repository and reference release expand the *HERV-K(HML-2) Human Pangenome* archive ([`dmworstell/hml2-pangenome`](https://github.com/dmworstell/hml2-pangenome), `v0.5.0`, 292 donors / 101 HML-2 loci) to all protein-coding human retroelements and polymorphic solo-LTRs, adding five-superpopulation allele frequencies, unbiased Hudson `F_ST`, exact autosomal Hardy-Weinberg tests, 1000 Genomes Project 30× tag-SNP LD cross-references, multi-omic chromatin/expression/GWAS annotations, and tabix-indexed VCF 4.2 and BED9 genomic tracks.

![Pan-HERV & Retroelement Reference v1.0 Landscape](figures/figR1_panherv_reference_landscape.png)

## Upgrade Summary (`HML-2 v0.5.0` -> `Pan-HERV v1.0`)

| Dimension | HML-2 Archive (`v0.5.0`) | Pan-HERV Reference (`v1.0`) |
| :--- | :--- | :--- |
| **Cohort Size** | 292 donors (584 haplotypes, HPRC R2) | **377 donors (754 haplotypes, HPRC R2 + R3)** (`127` AFR, `76` EAS, `61` SAS, `54` EUR, `50` AMR, `9` unassigned) |
| **Assayed Loci (`GRCh38`)** | 101 HML-2 loci | **9,988 loci** (`5,237` LINE-1, `4,250` HERVs, `448` other retrotransposons, `42` Metaviridae, `11` other LTR; **322** updated HML-2 loci) |
| **Pfam-Verified ATG-ORFs** | HML-2 `gag`/`pro`/`pol`/`env`/`rec`/`np9` | **16,013 Pfam-verified ATG-ORF features** (`8.73M` haplotype records; **6,165** GRCh38-disrupted or reference-absent ORFs rescued in donor haplotypes) |
| **Active LINE-1 Catalog** | Not included | **4,913** coding LINE-1 loci (**1,341** full-length dual-intact `ORF1p >= 300 aa` + `ORF2p >= 1,100 aa` replication-competent candidates) |
| **Population Genetics** | Per-locus structural counts | **2,489 polymorphic traits** with 5-superpopulation AFs, global & pairwise Hudson `F_ST` (median `0.0427`, 95th pct `0.2022`, max `0.8400`), exact autosomal HWE (`2,271/2,324` passing `P >= 1e-6`), and `240` population-private variants (`189` AFR-private) |
| **1KGP 30× Imputability** | HML-2 native variant benchmark | **1,775** `GOLD` (`r² >= 0.80`), **389** `UNTAGGED` (long-read only), **204** ancestry-specific, **105** suggestive |
| **Solo-LTR Purity & 5mC** | HML-2 solo-LTR counts | **217** polymorphic candidates purified into **127** canonical solo-LTRs + `40` LTR-adjacent VNTRs, with span-polarized PacBio 5mC polarity (`HML-2` vs `ERV1`/`HERV-E` `MWU P = 6.29e-5`), GTEx v10, and ENCODE |
| **Bioinformatics Tracks** | Excel / TSV only | **Tabix-indexed phased VCF 4.2** (`bcftools`-validated, `377` donors × `2,489` traits) + **color-coded UCSC/IGV BED9** (`9,600` intervals) |

![Superpopulation Retroelement Coding Burdens and Active LINE-1 Landscape](figures/figR2_superpop_burdens_and_l1_diversity.png)

---

## Repository Structure

```text
pan-herv-pangenome/
├── reference_v1.0/
│   ├── PanHERV_Pangenome_Reference_v1.0.xlsx          # Styled 12-sheet Excel reference workbook
│   ├── tables/                                        # 11 core reference TSVs + compressed 754-hap genotype & LD matrices
│   ├── genomic_tracks/
│   │   ├── pan_herv_v1.0_polymorphic_traits_GRCh38.vcf.gz (.tbi)   # Phased VCF 4.2 (377 donors x 2,489 traits)
│   │   ├── pan_herv_v1.0_all_loci_GRCh38.bed.gz (.tbi)             # Color-coded UCSC/IGV BED9 track (9,600 loci)
│   │   └── vcf_bcftools_validation_stats.txt
│   ├── reference_build_summary.json
│   ├── MD5SUMS
│   └── SHA256SUMS
├── figures/                                           # 7 publication-grade 300-DPI figures (figR1, figR2, fig1-fig5)
├── validation_20261212/                               # Public biobank PheWAS, trans-ancestry CS LD, GTEx peak & GCTA-COJO tables
├── pan_herv/                                          # Modular Python package (catalog, extraction, discovery, orfs, functional, release)
├── slurm/                                             # Reproducible SLURM cluster workflows
├── tests/                                             # 94 automated unit tests (including GCTA-COJO exact OLS verification)
├── SCHEMA_DATA_DICTIONARY.md                          # Column dictionary & statistical definitions
├── CITATION.cff
├── LICENSE                                            # MIT License (code)
└── DATA_LICENSE.md                                    # CC BY 4.0 (derived reference data & figures)
```

### Reference Workbook & TSV Directory (`reference_v1.0/tables/`)

| Sheet / File | Rows | Contents |
| :--- | ---: | :--- |
| `01_cohort_377_donors.tsv` | 377 | HPRC R2+R3 donor superpopulation, sex, cohort overlaps (`1KGP`, `MAGE`, `Epigenome`, `FIRE`, `EBV`), and diploid Pfam-intact retroelement burdens |
| `02_master_locus_catalog_GRCh38.tsv` | 9,988 | All GRCh38 primary + HPRC R3 net-new loci with coordinates, family/subfamily, structural presence frequencies, and Pfam coding features |
| `03_polymorphic_traits_popgen_754hap.tsv` | 2,489 | Full population genetics panel (`AF_ALL`, `AF_AFR/AMR/EAS/EUR/SAS`, global & max pairwise Hudson `F_ST`, `H_obs`/`H_exp`, exact autosomal `HWE_P`, 1KGP tag-SNPs, GWAS/QTL/epigenome flags) |
| `04_orf_intactness_by_locus_GRCh38.tsv` | 16,013 | All Pfam-verified ATG-initiated ORF locus-features across HERVs, LINE-1 `ORF1`/`ORF2`, and domesticated `Metaviridae` (`PNMA`/`RTL`/`ARC`) |
| `05_ref_disrupted_rescued_orfs_GRCh38.tsv` | 6,165 | GRCh38-disrupted or reference-absent ORFs restored to intact Pfam-verified coding state in human pangenome donor haplotypes |
| `06_line1_replication_competent_catalog.tsv` | 4,913 | Dedicated `LINE-1` `ORF1p` + `ORF2p` catalog highlighting `1,341` full-length dual-intact replication-competent (`RC`) candidates |
| `07_polymorphic_sololtr_217_purified_atlas.tsv` | 217 | Sequence-diff purified polymorphic solo-LTRs (`127` canonical solo-LTRs vs `40` VNTRs vs `32` large SVs) with PacBio 5mC polarity, GTEx v10, and ENCODE |
| `08_hml2_updated_377donor_reference.tsv` | 322 | Direct 377-donor / 754-haplotype update to the HML-2 reference including non-reference `HML2_SCAN` insertions |
| `09_tagsnps_gwas_qtl_functional_atlas.tsv` | 441 | `GOLD LD (r² >= 0.8)` genome-wide significant GWAS hits, MAGE fine-mapped eQTLs/sQTLs, and direct MAGE cis-eQTLs |
| `10_epigenome_fire_5mc_hic_kinnex_atlas.tsv` | 76 | Significant Fiber-seq FIRE chromatin accessibility, PacBio 5mC methylation, Hi-C TAD insulation, and Kinnex long-read RNA hits |
| `11_validated_mechanistic_leads_summary.tsv` | 10 | Curated mechanistic synthesis with Open Targets v4 `H4` colocalizations and killer-test verdicts |

---

## Quick Start

### 1. Query the Phased 377-Donor VCF with `bcftools`
```bash
# Inspect high-F_ST polymorphic retroelements on chromosome 15 (e.g., HML2_SCAN_00010 LACTB/TPM1 hub)
bcftools view -r chr15:63000000-63200000 \
  reference_v1.0/genomic_tracks/pan_herv_v1.0_polymorphic_traits_GRCh38.vcf.gz \
  | bcftools query -f '%CHROM\t%POS\t%ID\t%INFO/FAMILY\t%INFO/AF_AFR\t%INFO/AF_EUR\t%INFO/FST\t%INFO/TAG_SNP\t%INFO/TAG_R2\n'
```

### 2. Load the Color-Coded BED9 Track in IGV or UCSC Genome Browser
Load `reference_v1.0/genomic_tracks/pan_herv_v1.0_all_loci_GRCh38.bed.gz` (with `.tbi` alongside) on `GRCh38`:
- **Crimson (`192,57,43`):** Polymorphic HML-2
- **Deep blue (`29,91,155`):** Other polymorphic HERVs
- **Teal (`31,138,112`):** Polymorphic LINE-1 (`ORF1`/`ORF2`)
- **Amber (`217,119,6`):** Polymorphic solo-LTRs
- **Purple (`109,76,158`):** Domesticated `Metaviridae` (`PNMA`/`RTL`/`ARC`)
- **Slate grey (`148,163,184`):** Fixed / monomorphic elements

### 3. Run the Unit Test Suite & Verify Checksums
```bash
python3 -m unittest discover -s tests
cd reference_v1.0 && shasum -a 256 -c SHA256SUMS
```

---

## Key Mechanistic Highlights (`figures/fig1`–`fig5`)

- **Opposing Cis-Epigenetic Polarity (`figures/fig1_epigenetic_polarity_127sololtr.png`):** Across all 127 sequence-verified canonical solo-LTRs, `9/10` measurable non-zero HML-2 `LTR5_Hs` solo-LTRs hypomethylate their 5'-proximal 500 bp flank (down to `-42.3%` at `chr4:119.34 Mb`), whereas `7/7` `ERV1`/`HERV-E` canonical solo-LTRs hypermethylate flanking DNA (up to `+39.8%` at `LTR36 chr18`/`DLGAP1` and `+31.4%` at `HERV-E LTR2 chr3`/`CFAP91`; two-sided Mann-Whitney U `P = 6.29e-5`).
- **Flagship Cardiorenal-Metabolic Hub (`figures/fig2_hml2_scan_00010_cardiometabolic.png`, `figures/fig5_public_cohort_clinical_validation.png`):** Non-reference 968-bp `LTR5_Hs` solo-LTR `HML2_SCAN_00010` (`chr15:63.08 Mb`, `TSD=TTTTTC`, `r²_EUR = 1.00`, `r²_AFR = 0.80`) is uniformly protective across 13 renal, lipid, vascular, and clinical endpoints up to `n = 3.41M` (`Creatinine P = 3.27e-44`, `eGFR P = 3.87e-38`, `Cystatin C P = 6.13e-36`, `TG P = 2.05e-33`, `HDL P = 9.63e-33`, `SBP P = 4.20e-14`, clinical `CKD P = 2.71e-5` replicating in MVP `AA`/`HS`/`EU` and `CKDGen`, FinnGen R12 `RX_STATIN P = 7.65e-4`, `I9_HYPTENS P = 2.67e-3`, `CAD P = 4.72e-3`). GTEx v10 cis-peak and GCTA-COJO conditional audits exclude `LACTB` (`rs56318679` `+57.5 kb`, `CKD P = 0.83`, `CAD P = 0.82`, `r²_AFR = 0.044`) and lock `86.3%–100.0%` of the trans-ancestry 95% credible-set PIP across seven renal, IDL lipid, and **`TPM1` transcript-usage** QTLs onto the `1.35-kb` insertion bracket.
- **Co-Flagship Cardiovascular & Platelet Hub (`LTR5_Hs chr4:119.34 Mb`, `figures/fig5_public_cohort_clinical_validation.png`):** `POLYLTR_LTR5_Hs_chr4_119342533` (`-42.3%` 5'-face 5mC valley, `rs1814813`, `r²_ALL = 1.00`) captures `100.0%` of the 40-SNP platelet count credible set (`P = 1.18e-40` in `2.26M`), locks at `r²_AFR = 0.988` to the ascending aorta `ARLN` (`C4orf3`) eQTL lead, and reaches genome-wide clinical CAD (`P = 5.04e-12` in `1.46M`; FinnGen R12 `I9_CORATHER P = 8.64e-8`, `I9_IHD P = 5.07e-7`; Biobank Japan `EA CAD P = 7.6e-3`). Exact GCTA-COJO confirms BP-independent CAD (`P_cond = 2.81e-8` conditioned on `rs57516093`; `P_cond = 1.16e-5` conditioned on DBP lead `rs6844263`, while DBP itself collapses to `P_cond = 0.879`).
- **Secondary Validated Retroelement Leads & Honest Confounder Verdicts (`validation_20261212/`):** Exact ancestry-matched GCTA-COJO confirms `HML2_SCAN_00008` (`chr12:123.58 Mb`, `DDX55`/`TMED2`) as a completely independent secondary `HDL` (`P_cond = 9.32e-22`, `r²_EUR = 0.0016` vs `CCDC92`/`ZNF664`) and `WHRadjBMI` (`P_cond = 1.01e-11`) locus, and confirms `POLYLTR_MLT1A1_chr2` (`ENCODE dELS 0 bp`, `#1` `PLA2R1` adipose sQTL peak) as a trans-ancestry secondary Membranous Nephropathy modifier after joint conditioning on `rs17831251 + rs35771982` (`EU P_cond = 0.020`, `EA P_cond = 4.65e-5`, meta `P_cond = 4.16e-6`, `OR_cond = 1.21`; `PlatCrit` excluded at `P_cond = 0.120`). Also includes `CURATED_PNMA8B` (`p.Gly163Ser`, `98.3%` `PNMA8B` frontal cortex eQTL CS PIP, chronotype `P = 3.65e-8` with adjacent `rs145624414` `PIP = 0.878`), `HML-2 19q13.12` (`ZNF585A` polyA trap, Height `P = 5.55e-57`, FinnGen `8.13e-24`), and falsification/caveat audits for `HERV-W`/`NRCAM`, `HML-3 chr15` EBV (`P = 0.997`), and `HML2_SCAN_00020` (`LPA` KIV-2).

![Public Biobank Validation and Trans-Ancestry Fine-Mapping](figures/fig5_public_cohort_clinical_validation.png)

---

## Large Supporting Matrix & Licensing

- **Full Per-Haplotype Pfam ORF Matrix (`50 MB`, `8,730,996` rows):** `pan_herv_clean_pfam_orfs_GRCh38.tsv.gz` is intended for Zenodo deposit alongside this repository (too large for standard git tracking without LFS; documented in `reference_v1.0/reference_build_summary.json`).
- **Licenses:** Original analysis code is released under the **MIT License** (`LICENSE`). Derived reference tables, genomic tracks, and figures are released under **CC BY 4.0** (`DATA_LICENSE.md`). Underlying assemblies and public functional resources retain their source licenses (HPRC R2/R3, 1KGP 30×, MAGE, GTEx v10, ENCODE, Open Targets Platform v4, HPRC Epigenome, Fiber-seq FIRE).

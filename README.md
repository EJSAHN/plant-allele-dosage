# Baseline allelic expression predicts transcript responses to gene dosage changes in *Vitis* and *Populus*

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Analysis code, upstream SCINet Ceres Slurm pipelines, frozen reference functional annotation tables, summary verification tables, and automated unit tests accompanying the Research Article:

> **Baseline allelic expression predicts transcript responses to gene dosage changes in *Vitis* and *Populus***  
> Ezekiel Ahn, Insuck Baek, Sunchung Park, Moon S. Kim, and Lyndel W. Meinhardt  
> *Agricultural Research Service, United States Department of Agriculture (USDA-ARS), Beltsville, MD 20705, USA*

---

## Overview

Across *Vitis vinifera* somatic deletions on Chromosomes 2 and 5 (126 WGS-confirmed hemizygous genes) and 100 *Populus deltoides* × *P. nigra* F₁ trees derived from gamma-irradiated *P. nigra* pollen (128 WGS-confirmed segmental CNVs plus 11 confirmed triploids; 300 RNA-seq libraries), this repository provides:

1. **Upstream HPC Alignment, N-Masking, and Phasing Pipelines (`pipelines/scinet_ceres/`)** — Complete 4-stage Slurm workflows (`stage1_vitis_standard`, `stage2_vitis_nmask`, `stage3_populus_nmask`, `stage4_populus_phasing`) with bundled sample/gene manifests (`meta/`) and SHA-256-verified Ensembl Plants reference downloads.
2. **Core Phasing & CNV Algorithms (`src/phasing/`)** — Zero-leakage LOTO-EM 4-haplotype phasing (`phase_fullsib_haplotypes.py`), 2-pass diploid-anchored N-masked WGS CNV calling (`aggregate_nmask_wgs_cnv.py`), and parental pseudo-testcross SNP extraction (`extract_testcross_snps.py`).
3. **Frozen Reference Functional Annotations (`data/ref_annotations/`)** — Version-pinned *Vitis vinifera* Ensembl Plants release 52 (`vitis_12x_ensembl52_gene_annotations.tsv.gz`, SHA-256 `60925ecb784172d8565682988c0497fd6129cbea2d73c16d852c714fe6a468fe`) and *Populus trichocarpa* Pop_tri_v4 Ensembl Plants release 63 + UniProtKB taxon 3694 GO/protein-name lookup (`populus_v4_ensembl_go_desc.tsv.gz`, SHA-256 `2a788a5b109ce039be375e17d9b61ddc5466b79fa48c101b6d51f6aa3972a779`), accompanied by reproducible rebuild scripts.
4. **End-to-End Downstream Statistical Analysis (`src/grapevine/`, `src/populus/`, `src/figures/`)** — Full producer-to-consumer workflow from HPC count/ASE exports through York/SIMEX EIV regression, LOTO RNA–WGS identity auditing, tree-level Wilcoxon TOST equivalence testing, shared-ramet sensitivity, unaltered diploid (`CN=2`) *trans* HC3/LOO Gene Balance sensitivity, and publication figure generation.
5. **Standalone Verification & Unit-Test Suite (`src/verify_summary_tables.py`, `tests/`)** — Runs immediately out of the box with zero external sequencing downloads, independently recomputing manuscript summary statistics from bundled intermediate tables (`data/summary_tables/`) and stress-testing triploid ploidy classification, 4-haplotype phasing, and CNV calling on synthetic ground-truth cohorts.

---

## Quick Start (Standalone Verification — Runs Out of the Box)

Requires Python ≥ 3.10. Install dependencies:

```bash
pip install -r requirements.txt
```

Verify repository integrity:

```bash
# Linux / WSL / Git Bash
sha256sum -c SHA256SUMS.txt

# macOS
shasum -a 256 -c SHA256SUMS.txt
```

Run the standalone verification script and unit tests (no HPC downloads or raw FASTQ files needed):

```bash
# 1. Independently recompute grapevine York/SIMEX EIV, Populus 88-tree CN=2 OLS+HC3,
#    tree-level TOST equivalence tests, and shared-ramet sensitivity parity:
python src/verify_summary_tables.py

# 2. Synthetic ground-truth validation of triploid 3n_1M2P / 3n_2M1P classification & phasing:
python tests/test_triploid_ploidy_and_phasing.py

# 3. End-to-end phasing, maternal/paternal CNV calling, and diploid-anchoring test suite:
python tests/test_phasing_and_cnv_suite.py
```

---

## Full Cohort Re-execution (From Raw Sequencing Accessions)

All raw sequencing data are publicly archived:
- ***Vitis vinifera*** (72 RNA-seq + 2 WGS; Rodríguez-Lorenzo et al., 2023; Carbonell-Bejerano et al., 2017): ENA **PRJEB60837**, NCBI SRA **PRJNA301084**
- ***Populus deltoides* × *P. nigra* F₁** (3 parental WGS + 100 F₁ WGS + 300 F₁ RNA-seq; Henry et al., 2015; Bastiaanse et al., 2019, 2021): NCBI SRA **PRJNA241273**, **PRJNA646735**

### Step A. Run Upstream Slurm Pipelines (`pipelines/scinet_ceres/`)

```bash
export SLURM_ACCOUNT=<your_slurm_account>   # SBATCH_ACCOUNT is also honored
export PROJECT_ROOT=/path/to/plant_allele_dosage_work

bash pipelines/scinet_ceres/stage1_vitis_standard/START_FULL72_CERES.sh
bash pipelines/scinet_ceres/stage2_vitis_nmask/START_FULL36_CODE4.sh
bash pipelines/scinet_ceres/stage3_populus_nmask/START_FULL_CODE5.sh
bash pipelines/scinet_ceres/stage4_populus_phasing/START_FULL_CODE6.sh
```

See [pipelines/scinet_ceres/README.md](pipelines/scinet_ceres/README.md) for pinned Ensembl Plants FASTA/GTF URLs, SHA-256 checksums, smoke tests, recovery scripts, and the exact `unzip` commands that stage Stage 1–4 exports into `$PLANT_ALLELE_DOSAGE_DIR/data/ceres_*`.

### Step B. Run Downstream Python Pipeline (`src/`)

Set `PLANT_ALLELE_DOSAGE_DIR` to your staged data/results directory (defaults to the repository root if omitted):

```bash
export PLANT_ALLELE_DOSAGE_DIR=/path/to/plant-allele-dosage
```

| Stage | Script | Primary Outputs |
|---|---|---|
| *Vitis* 01 | `src/grapevine/01_resolve_garnacha_and_qc.py` | `results/sample_qc_and_garnacha_diagnostics.csv`, `results/counts_diploid_norm_72samples.tsv.gz`, `results/garnacha_36samples_resolved_table.csv` |
| *Vitis* 02 | `src/grapevine/02_tempranillo_dosage_response.py` | `results/tempranillo_gene_dosage_table.csv`, `results/tempranillo_context_dosage_summary.csv` |
| *Vitis* 03 | `src/grapevine/03_wgs_anchored_ase_mechanism.py` | `results/tempranillo_ase_phased_snps.csv`, `results/tempranillo_ase_gene_model.csv` |
| *Vitis* 04 | `src/grapevine/04_garnacha_replication_and_audit.py` | `results/garnacha_vs_tempranillo_chr2_loh_genes.csv` |
| *Vitis* 05 | `src/grapevine/05_deep_diagnostics_and_genome_scan.py` | `results/sample_72_tissue_stage_audit.csv`, `results/tempranillo_126_hemizygous_master_annotated.csv` (initial) |
| *Vitis* 06 | `src/grapevine/06_nmask_ase_indel_chr9_audit.py` | `results/counts_diploid_norm_tempranillo36_code4_nmask.tsv.gz`, `results/tempranillo_code4_nmask_ase_gene_model.csv`, `results/tempranillo_code4_nmask_indelfree100_gene_model.csv`, `results/tempranillo_code4_nmask_phased_snps.csv` |
| *Vitis* 07 | `src/grapevine/07_garnacha_trans_and_het_audit.py` | `results/tempranillo_126_hemizygous_master_annotated.csv` (with Ensembl 52 annotations), `results/tempranillo_code4_context6_official.csv` |
| *Vitis* 08 | `src/grapevine/08_annotate_ensembl52_genes.py` | Verifies/rebuilds `data/ref_annotations/vitis_12x_ensembl52_gene_annotations.tsv.gz` (`--fetch-remote` for live Ensembl 52 FTP) and refreshes `ensembl52_description` |
| *Vitis* 09 | `src/grapevine/09_eiv_cross_tissue_and_heterogeneity.py` | `results/revision_reanalysis_summary.json` |
| *Populus* 00 | `src/populus/00_fetch_populus_annotations.py` | Verifies/rebuilds `data/ref_annotations/populus_v4_ensembl_go_desc.tsv.gz` (`--fetch-remote` for live Ensembl 63 + UniProtKB 3694) |
| *Populus* 01 | `src/populus/01_rna_wgs_loto_identity_audit.py` | `results/v3_loto_rna_wgs_audit.json`, `results/v3_rna300_cnv_fingerprint.csv`, `results/v3_loto_2n_matches.csv` |
| *Populus* 02 | `src/populus/02_dosage_and_haplotype_analysis.py` | `results/v3_populus_definitive_results.json`, `results/v3_populus_cnv_events_master_128.csv`, `results/v3_populus_cn1_nmask_hap_matched.csv`, `results/v3_populus_cn3_nmask_hap_matched.csv`, `results/v3_populus_paired_del_ins.csv` |
| *Populus* 03 | `src/populus/03_split_half_and_diploid_trans_controls.py` | `results/v3_extra_controls_summary.json` |
| *Populus* 04 | `src/populus/04_cnv_fingerprint_and_e2_pertree.py` | `results/v31_e2_per_tree_88diploids.csv`, `results/v31_vitis_eiv54_inputs.csv`, `results/populus_cnv_fingerprint_and_e2_summary.json` |
| *Populus* 05 | `src/populus/05_e2_hc3_and_loo_sensitivity.py` | `results/v32_e2_full_sensitivity_table.csv`, `results/v32_review_revisions.json` |
| *Populus* 06 | `src/populus/06_tree_level_tests_and_ramet_sensitivity.py` | `results/v33_tree_level_endpoints.csv`, `results/v33_ramet_sensitivity_summary.csv`, `results/v33_triploid_binned_curves.csv`, `results/v33_cnv_fingerprint_audit_300runs.csv`, `results/v33_review_revisions.json` |
| *Populus* 07 | `src/populus/07_reclassification_and_cross_dosage_validation.py` | `results/v40_reclassification_validation_stats.json`, `results/v40_reclassification_summary.csv`, `results/v40_paired_2783_by_chrom.csv`, `results/v40_reclassification_per_tree52.csv`, `results/v41_paired_2763_cn3_eval.csv`, `results/v41_disjoint_splits_25.csv`, `results/v41_whole_tree_bootstrap_500.csv` |
| Figures | `src/figures/generate_publication_figures.py` | Publication figures (Figures 1–5 and Supplemental Figures S1–S4) |
| Figure S5 | `src/figures/generate_figure_s5_reclassification.py` | Supplemental Figure S5 (deletion candidate turnover, cross-dosage CN=3 validation, disjoint-tree & whole-tree resampling checks, and 13/13 chromosome opposite rank correlations) |

---

## Repository Structure

```text
├── README.md
├── LICENSE                                  # MIT License + USDA-ARS 17 U.S.C. 105 notice
├── CITATION.cff                             # Machine-readable citation metadata (with ORCID)
├── .zenodo.json                             # Zenodo archival metadata
├── .gitattributes                           # Enforces LF line endings across platforms
├── requirements.txt                         # Pinned minimum Python package versions
├── SHA256SUMS.txt                           # SHA-256 checksums for all tracked files
├── data/
│   ├── ref_annotations/                     # Frozen Ensembl Plants 52 (Vitis) & 63 + UniProt (Populus) lookups
│   └── summary_tables/                      # Bundled canonical tables for out-of-the-box verification
├── pipelines/
│   └── scinet_ceres/                        # 4-stage Slurm HPC pipelines + sample/gene manifests
│       ├── README.md
│       ├── stage1_vitis_standard/
│       ├── stage2_vitis_nmask/
│       ├── stage3_populus_nmask/
│       └── stage4_populus_phasing/
├── src/
│   ├── verify_summary_tables.py             # Standalone verification of all summary statistics
│   ├── phasing/                             # Core Populus 4-haplotype phasing & CNV algorithms
│   ├── grapevine/                           # Vitis downstream scripts (01–09)
│   ├── populus/                             # Populus downstream scripts (00–07)
│   └── figures/                             # Publication figure generators (Figs 1–5, S1–S5)
└── tests/
    ├── test_triploid_ploidy_and_phasing.py  # Triploid synthetic ground-truth validation
    └── test_phasing_and_cnv_suite.py        # End-to-end phasing & CNV unit test suite
```

---

## Citation

If you use this code or analysis framework, please cite our manuscript and the archival Zenodo release (previous release v1.0.1 [DOI: 10.5281/zenodo.24694517](https://doi.org/10.5281/zenodo.24694517); v1.1.0 Zenodo DOI to be minted upon release; see [CITATION.cff](CITATION.cff)).

## License

This work was prepared by employees of the United States Department of Agriculture, Agricultural Research Service (USDA-ARS) as part of their official duties. Under 17 U.S.C. 105, works of the U.S. Government are not subject to domestic copyright protection in the United States. Outside the United States, and to the extent any copyright applies, this software is released under the [MIT License](LICENSE).

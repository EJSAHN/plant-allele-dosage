# Pre-existing Allelic Expression and Plant Dosage Prediction (*Vitis* and *Populus*)

Analysis code, SNP N-masked WGS CNV and full-sibling 4-haplotype EM-HMM phasing modules, standalone unit and triploid-simulation tests, publication figure scripts, and machine-readable summary verification tables accompanying:

> Ahn E., Baek I., Kim M.S., and Meinhardt L.W. (2026). *Pre-existing allelic expression predicts transcript responses to deletions, trisomies, and triploids in Vitis and Populus.*

---

## 1. Quick Standalone Verification (No External Data Required)

Install minimum tested Python dependencies (Python >= 3.10) and run directly from the repository root:

```bash
pip install -r requirements.txt

# 1. Verify file integrity via SHA-256 checksums (Linux/macOS/Git Bash)
sha256sum -c SHA256SUMS.txt

# 2. Independently recompute Vitis York/SIMEX EIV, Populus 88-tree CN=2 trans (OLS/HC3),
#    all 8 tree-level TOST equivalence endpoints, and shared-ramet weighting parity
python src/verify_summary_tables.py

# 3. Verify WGS-only ploidy classification on 100 real F1 QC fixtures (89 2n, 10 3n_1M2P, 1 3n_2M1P)
#    and triploid-aware 4-haplotype phasing with bit-for-bit zero-leakage assertions
python tests/test_triploid_ploidy_and_phasing.py

# 4. Run synthetic low-depth phasing stress benchmarks, 2-pass diploid CNV normalization,
#    testcross SNP filtering, and CN=3 zygosity classification tests
python tests/test_phasing_and_cnv_suite.py
```

All three Python verification/test commands exit with status `0` using only the bundled tables in `data/summary_tables/` and the 100 WGS QC JSON fixtures in `tests/fixtures/wgs_qc/`.

---

## 2. Repository Layout

- `src/verify_summary_tables.py` — Standalone verification script independently recomputing core statistical tables from `data/summary_tables/` and cross-checking `v33_canonical_stats.json`.
- `src/phasing/` — Core haplotype-phasing and WGS CNV modules:
  - `extract_testcross_snps.py` — Parental testcross SNP selection with N-mask enforcement, INDEL proximity exclusion, and minimum spacing.
  - `aggregate_nmask_wgs_cnv.py` — Two-pass diploid-calibrated N-masked WGS copy-number segmentation and ploidy classification.
  - `phase_fullsib_haplotypes.py` — Triploid-aware 4-haplotype EM-HMM phasing (diploid Phase-1 learning with zero triploid/CNV leakage + ploidy-specific Phase-2 decoding).
- `src/grapevine/` — Full-cohort *Vitis vinifera* downstream scripts:
  - `nmask_ase_indel_chr9_audit.py` — N-masked vs. standard mapping-bias audit, INDEL-free (±100 bp) ASE modeling, and Chromosome 9 diploid verification.
  - `garnacha_trans_and_het_audit.py` — Garnacha diploid Chromosome 5 *trans* screen, LOH profiling, and heterozygosity-density tests.
  - `eiv_cross_tissue_and_heterogeneity.py` — York (2004) EIV, SIMEX, zero-overlap cross-tissue splits, Cochran *Q* / *I*² / τ² heterogeneity, and SNP-level TB purity filtering.
- `src/populus/` — Full-cohort *Populus deltoides* × *P. nigra* downstream scripts:
  - `rna_wgs_loto_identity_audit.py` — Leave-one-tree-out (LOTO) RNA–WGS ASE identity matching and 1,000-iteration in-silico swap power benchmark.
  - `dosage_and_haplotype_analysis.py` — Nested cohort screening sensitivity, CN=1/CN=3 dosage prediction, 4-haplotype matching, triploid controls, and Birchler Gene Balance functional classes.
  - `split_half_and_diploid_trans_controls.py` — Disjoint 44-vs.-44 diploid split-half paired residual tests and fixed-denominator eQTL checks.
  - `cnv_fingerprint_and_e2_pertree.py` — Dual unmasked/N-masked per-replicate CNV fingerprinting, 88-tree covariate-adjusted CN=2 OLS/HC3 models, and grapevine 54-gene EIV export.
  - `tree_level_tests_and_ramet_sensitivity.py` — Tree-level Wilcoxon TOST equivalence, binned triploid curves, and shared-ramet weighting sensitivity (`primary_run_equal_256`, `ramet_balanced_250`, `one_run_per_ramet_250`).
- `src/figures/generate_publication_figures.py` — Generates all 5 Main Figures and 4 Supplemental Figures (300 DPI PNG + vector PDF) from full workspace outputs.
- `tests/` — Standalone unit/stress test suites and 100 real F1 WGS QC JSON fixtures (`tests/fixtures/wgs_qc/`).
- `data/summary_tables/` — Compact machine-readable summary CSV/JSON verification tables (`v31_vitis_eiv54_inputs.csv`, `v31_e2_per_tree_88diploids.csv`, `v32_e2_full_sensitivity_table.csv`, `v33_tree_level_endpoints.csv`, `v33_triploid_binned_curves.csv`, `v33_ramet_sensitivity_summary.csv`, `v33_cnv_fingerprint_audit_300runs.csv`, `v33_canonical_stats.json`).
- `SHA256SUMS.txt` — SHA-256 verification checksums for all tracked repository files.
- `CITATION.cff` & `.zenodo.json` — Standard software citation and Zenodo archival metadata.

---

## 3. Public Sequencing Data Accessions & Full-Pipeline Directory Conventions

Full-cohort scripts under `src/grapevine/`, `src/populus/`, and `src/figures/` read count, allele-specific expression, and WGS matrices generated from the following public sequencing archives (set workspace root via environment variable `PLANT_ALLELE_DOSAGE_DIR`; defaults to repository root):

- ***Vitis vinifera* RNA-seq (72 libraries):** ENA BioProject `PRJEB60837`
- ***Vitis vinifera* WGS (Tempranillo Tinto & Blanco):** NCBI SRA `PRJNA301084`
- ***Populus* parental & 100 F1 WGS:** NCBI SRA `PRJNA241273`
- ***Populus* F1 expanding-leaf RNA-seq (300 libraries):** NCBI SRA `PRJNA646735`

In full-cohort scripts, legacy HPC stage labels refer to the upstream alignment/phasing stages:
- `CODE3` / `data/ceres_v1.0.2/` — Standard *V. vinifera* 12X reference alignment (72 RNA + 2 WGS libraries).
- `CODE4` / `data/ceres_code4_nmask_v1.0.0/` — Whole-genome SNP N-masked *V. vinifera* realignment (1,223,470 SNPs masked; 36 Tempranillo RNA libraries).
- `CODE5` / `data/ceres_code5_populus_v1.0.0/` — Whole-genome SNP N-masked *Populus* Pop_tri_v4 RNA-seq/WGS realignment (15,175,932 SNPs masked; 300 RNA + 100 F1 WGS libraries).
- `CODE6` / `data/ceres_code6_populus_phasing_v1.1.0/` — N-masked F1 WGS diploid-calibrated CNV calls, ploidy calls, and triploid-aware 4-haplotype phasing.

---

## 4. Funding & License

Supported by U.S. Department of Agriculture, Agricultural Research Service (USDA-ARS), In-House Projects Nos. `8042-21220-258-000-D` and `8042-21000-303-000-D`.

Released under the [MIT License](LICENSE). Contributions by USDA-ARS employees as part of their official duties are works of the U.S. Government not subject to domestic copyright protection under 17 U.S.C. 105.

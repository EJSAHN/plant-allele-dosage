# Pre-existing Allelic Expression and Plant Dosage Prediction (*Vitis* and *Populus*)

End-to-end HPC SLURM alignment/phasing workflows, SNP N-masked WGS CNV and full-sibling 4-haplotype EM-HMM phasing modules, complete downstream *Vitis* and *Populus* Python analysis scripts, publication figure code, standalone unit and triploid-simulation tests, and machine-readable summary verification tables accompanying:

> Ahn E., Baek I., Kim M.S., and Meinhardt L.W. (2026). *Pre-existing allelic expression predicts transcript responses to deletions, trisomies, and triploids in Vitis and Populus.*

---

## 1. Quick Standalone Verification (No External Sequencing Data Required)

Install minimum tested Python dependencies (Python >= 3.10; requires `scipy>=1.11` for `scipy.stats.false_discovery_control` and `matplotlib>=3.8` for bold-italic mathtext `\mathbfit{}`) and run directly from the repository root:

```bash
pip install -r requirements.txt

# 1. Verify file integrity via SHA-256 checksums
sha256sum -c SHA256SUMS.txt          # Linux / Git Bash
# shasum -a 256 -c SHA256SUMS.txt    # macOS alternative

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

**Verification scope:** Commands 1–4 above execute out-of-the-box using only the bundled verification tables in `data/summary_tables/` and the 100 F1 WGS QC JSON fixtures in `tests/fixtures/wgs_qc/`. Re-running the full upstream/downstream cohort pipelines and regenerating Figures 1–5 / Supplemental Figures S1–S4 requires raw/processed matrices generated from the four public sequencing archives listed in Section 3.

---

## 2. End-to-End Pipeline Execution Order

Set `PLANT_ALLELE_DOSAGE_DIR` to your workspace root (defaults to repository root) containing upstream outputs under `data/` and writing derived tables into `results/`:

| Stage | Script / Workflow | Primary Outputs |
|---|---|---|
| HPC 1 (*Vitis* Std) | `pipelines/scinet_ceres/stage1_vitis_standard/` | `data/ceres_v1.0.2/` (72 RNA counts, WGS depth, joint SNP ADs) |
| HPC 2 (*Vitis* N-mask) | `pipelines/scinet_ceres/stage2_vitis_nmask/` | `data/ceres_code4_nmask_v1.0.0/` (1.22M SNP N-masked counts, ASE, INDELs, Chr9 WGS) |
| HPC 3 (*Populus* N-mask) | `pipelines/scinet_ceres/stage3_populus_nmask/` | `data/ceres_code5_populus_v1.0.0/` (15.18M SNP N-masked 300 RNA & 100 WGS matrices) |
| HPC 4 (*Populus* Phasing) | `pipelines/scinet_ceres/stage4_populus_phasing/` (wraps `src/phasing/`) | `data/ceres_code6_populus_phasing_v1.1.0/aggregated/` (WGS ploidy, N-masked CNVs, 4-haplotype calls) |
| *Vitis* 01 | `src/grapevine/01_resolve_garnacha_and_qc.py` | `results/counts_diploid_norm_72samples.tsv.gz`, `results/sample_qc_and_garnacha_diagnostics.csv` |
| *Vitis* 02 | `src/grapevine/02_tempranillo_dosage_response.py` | `results/tempranillo_gene_dosage_table.csv` |
| *Vitis* 03 | `src/grapevine/03_wgs_anchored_ase_mechanism.py` | `results/tempranillo_ase_gene_model.csv`, `results/tempranillo_ase_phased_snps.csv` |
| *Vitis* 04 | `src/grapevine/04_garnacha_replication_and_audit.py` | `results/garnacha_36samples_resolved_table.csv`, `results/garnacha_chr2_250kb_loh.csv` |
| *Vitis* 05 | `src/grapevine/05_deep_diagnostics_and_genome_scan.py` | `results/sample_72_tissue_stage_audit.csv` |
| *Vitis* 06 | `src/grapevine/06_nmask_ase_indel_chr9_audit.py` | `results/counts_diploid_norm_tempranillo36_code4_nmask.tsv.gz`, `results/tempranillo_code4_nmask_*`, `results/chr9_wgs_and_rna_audit.csv` |
| *Vitis* 07 | `src/grapevine/07_garnacha_trans_and_het_audit.py` | `results/tempranillo_126_hemizygous_master_annotated.csv`, `results/tempranillo_code4_context6_official.csv` |
| *Vitis* 08 | `src/grapevine/08_eiv_cross_tissue_and_heterogeneity.py` | `results/revision_reanalysis_summary.json` |
| *Populus* 01 | `src/populus/01_rna_wgs_loto_identity_audit.py` | `results/v3_rna_wgs_loto_identity_300runs.csv`, `results/v3_rna_wgs_identity_audit_summary.json` |
| *Populus* 02 | `src/populus/02_dosage_and_haplotype_analysis.py` | `results/v3_populus_cn1_nmask_hap_matched.csv`, `results/v3_populus_cn3_nmask_hap_matched.csv`, `results/v3_populus_paired_del_ins.csv`, `results/v3_populus_cnv_events_master_128.csv`, `results/v3_populus_definitive_results.json` |
| *Populus* 03 | `src/populus/03_split_half_and_diploid_trans_controls.py` | `results/v3_extra_controls.json` |
| *Populus* 04 | `src/populus/04_cnv_fingerprint_and_e2_pertree.py` | `results/v31_e2_per_tree_88diploids.csv`, `results/v31_vitis_eiv54_inputs.csv`, `results/v31_rna_wgs_cnv_fingerprint_nmask128.csv`, `results/v31_review_revisions.json` |
| *Populus* 05 | `src/populus/05_e2_hc3_and_loo_sensitivity.py` | `results/v32_e2_full_sensitivity_table.csv`, `results/v32_review_revisions.json` |
| *Populus* 06 | `src/populus/06_tree_level_tests_and_ramet_sensitivity.py` | `results/v33_tree_level_endpoints.csv`, `results/v33_triploid_binned_curves.csv`, `results/v33_ramet_sensitivity_summary.csv`, `results/v33_cnv_fingerprint_audit_300runs.csv`, `results/v33_review_revisions.json` |
| Figures | `src/figures/generate_publication_figures.py` | `figures_v33/Figure_1..5` and `Figure_S1..S4` (300 DPI PNG + vector PDF; falls back to `data/summary_tables/` for bundled canonical stats) |

---

## 3. Public Sequencing Data Accessions & HPC Stage Labels

Raw sequencing reads are publicly archived under:
- ***Vitis vinifera* RNA-seq (72 libraries):** ENA BioProject `PRJEB60837`
- ***Vitis vinifera* WGS (Tempranillo Tinto & Blanco):** NCBI SRA `PRJNA301084`
- ***Populus* parental & 100 F1 WGS:** NCBI SRA `PRJNA241273`
- ***Populus* F1 expanding-leaf RNA-seq (300 libraries):** NCBI SRA `PRJNA646735`

Upstream SLURM scripts under `pipelines/scinet_ceres/` use parameterized environment variables (`PROJECT_ROOT`, `SLURM_ACCOUNT`) rather than cluster-specific paths. Legacy HPC stage identifiers retained in internal script/directory names correspond to:
- `CODE3` (`stage1_vitis_standard`) — Standard *V. vinifera* 12X reference alignment (72 RNA + 2 WGS libraries).
- `CODE4` (`stage2_vitis_nmask`) — Whole-genome SNP N-masked *V. vinifera* realignment (1,223,470 SNPs; 36 Tempranillo RNA libraries).
- `CODE5` (`stage3_populus_nmask`) — Whole-genome SNP N-masked *Populus* Pop_tri_v4 realignment (15,175,932 SNPs; 300 RNA + 100 F1 WGS libraries).
- `CODE6` (`stage4_populus_phasing`) — N-masked F1 WGS diploid-calibrated CNV segmentation, ploidy calling, and triploid-aware 4-haplotype phasing.

---

## 4. Funding & License

Supported by U.S. Department of Agriculture, Agricultural Research Service (USDA-ARS), In-House Projects Nos. `8042-21220-258-000-D` and `8042-21000-303-000-D`.

Works prepared by USDA-ARS employees as part of their official duties are not subject to domestic copyright protection in the United States under 17 U.S.C. 105. Outside the United States, and to the extent any copyright applies, this repository is released under the [MIT License](LICENSE).

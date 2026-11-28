# Pre-existing Allelic Expression and Plant Dosage Prediction (*Vitis* and *Populus*)

Analysis code, haplotype-phasing modules, unit tests, and summary verification tables accompanying:

> Ahn E., Baek I., Kim M.S., and Meinhardt L.W. (2026). *Pre-existing allelic expression predicts transcript responses to deletions, trisomies, and triploids in Vitis and Populus.*

## Quick Standalone Verification
Install minimum tested Python dependencies (`pip install -r requirements.txt`) and run directly from the repository root:

```bash
python src/verify_summary_tables.py                 # Recomputes Vitis EIV (York/SIMEX), Populus 88-tree CN=2 trans (OLS/HC3), tree-level TOST, and ramet-weighting parity
python tests/test_triploid_ploidy_and_phasing.py    # Verifies WGS ploidy classification on 100 real F1 QC fixtures and triploid-aware phasing
python tests/test_phasing_and_cnv_suite.py          # Runs synthetic low-depth phasing, 2-pass diploid CNV normalization, and zero-leakage tests
```

## Repository Layout
- `src/phasing/` — SNP N-masked testcross extraction, diploid-calibrated WGS CNV segmentation, and triploid-aware 4-haplotype EM-HMM phasing.
- `src/grapevine/` — *Vitis vinifera* N-masked ASE/INDEL/Chr9 auditing, Garnacha diploid *trans* control, and York/SIMEX EIV analysis.
- `src/populus/` — *Populus deltoides* × *P. nigra* LOTO RNA–WGS identity auditing, CN=1/CN=3/4-haplotype/triploid dosage analysis, diploid CN=2 functional controls, and tree-level / ramet-weighting sensitivity analyses.
- `src/figures/` — Publication figure generation script (Figures 1–5 and Supplemental Figures S1–S4).
- `src/verify_summary_tables.py` — Standalone verification script reproducing summary statistics from `data/summary_tables/`.
- `tests/` — Unit tests, synthetic stress benchmarks, and 100 F1 WGS QC JSON fixtures.
- `data/summary_tables/` — Compact machine-readable summary CSV/JSON tables required for standalone verification.

## Public Sequencing Data Accessions
Full pipeline scripts in `src/grapevine/` and `src/populus/` expect count and allele-specific expression matrices generated from public archives (configure workspace root via environment variable `PLANT_ALLELE_DOSAGE_DIR`):
- *Vitis vinifera* RNA-seq (72 libraries): ENA BioProject `PRJEB60837`
- *Vitis vinifera* WGS (Tempranillo Tinto & Blanco): NCBI SRA `PRJNA301084`
- *Populus* parental & 100 F1 WGS: NCBI SRA `PRJNA241273`
- *Populus* F1 expanding-leaf RNA-seq (300 libraries): NCBI SRA `PRJNA646735`

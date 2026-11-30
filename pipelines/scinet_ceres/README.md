# Upstream SCINet Ceres Slurm Pipelines

This directory contains the four production Slurm pipelines executed on the USDA-ARS SCINet Ceres HPC cluster to generate all alignment counts, WGS depth tables, N-masked allele-specific expression (ASE) matrices, and *Populus* 4-haplotype phasing calls from public raw sequencing accessions.

## Prerequisites

1. Set your Slurm allocation account and working directory before submitting any stage (both `SLURM_ACCOUNT` and `SBATCH_ACCOUNT` are honored):

```bash
export SLURM_ACCOUNT=<your_slurm_account>
export PROJECT_ROOT=/path/to/plant_allele_dosage_work
```

2. All launchers resolve their own stage directory (`CODE_DIR`) automatically via `BASH_SOURCE[0]` and pass `--account="${SLURM_ACCOUNT}"` to every `sbatch` call, so each stage can be launched directly from a clone of this repository without copying files into a separate `code/` tree.

3. Sample and gene manifests are bundled directly under each stage's `meta/` directory:
   - `stage1_vitis_standard/meta/`: `grape72_samples.tsv`, `wgs2_samples.tsv`, `vitis_12x_dna_gene_manifest.tsv.gz`
   - `stage2_vitis_nmask/meta/`: `tempranillo36_samples.tsv`, `wgs2_samples.tsv`, `vitis_12x_dna_gene_manifest.tsv.gz`
   - `stage3_populus_nmask/meta/`: `parent_wgs3.tsv`, `f1_wgs100.tsv`, `f1_rna300.tsv`
   - `stage4_populus_phasing/meta/`: `f1_wgs100.tsv`

4. Reference genome FASTAs and GTFs are downloaded automatically from official Ensembl Plants release archives during Stage 1 (`00_prep_ref.sh`) and Stage 3 (`00a_prep_pop_ref.sh`), unless pre-staged under `ref_bundle/`, and verified against pinned SHA-256 checksums:
   - *Vitis vinifera* 12X.52 GTF: `https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-52/gtf/vitis_vinifera/Vitis_vinifera.12X.52.gtf.gz` (`SHA-256: 6d521d23ebc64b94c4e38ec115dc810b0e8eff35cc16a26152c6d27b22fe319b`)
   - *Vitis vinifera* 12X.52 FASTA: `https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-52/fasta/vitis_vinifera/dna/Vitis_vinifera.12X.dna.toplevel.fa.gz` (`SHA-256: 9b839b41d507cdbe35d2ddf645d9391798a8615fdab60afd8085d4628fa52b9f`)
   - *Populus trichocarpa* Pop_tri_v4.60 GTF: `https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/gtf/populus_trichocarpa/Populus_trichocarpa.Pop_tri_v4.60.gtf.gz` (`SHA-256: f03d6d488e22576e78574e3c48df7ab7fd339f6708d48c509d194fb8b5261c1d`)
   - *Populus trichocarpa* Pop_tri_v4.60 FASTA: `https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/fasta/populus_trichocarpa/dna/Populus_trichocarpa.Pop_tri_v4.dna.toplevel.fa.gz`

## Stage Execution Order

```bash
# Stage 1: Vitis 72 RNA-seq + 2 WGS (Ensembl Plants 12X.52 standard reference)
bash pipelines/scinet_ceres/stage1_vitis_standard/START_FULL72_CERES.sh

# Stage 2: Vitis Tempranillo 36 RNA-seq N-masked realignment + INDEL/Chr9 audits
bash pipelines/scinet_ceres/stage2_vitis_nmask/START_FULL36_CODE4.sh

# Stage 3: Populus 3 parental WGS + 100 F1 WGS + 300 F1 RNA-seq N-masked realignment
bash pipelines/scinet_ceres/stage3_populus_nmask/START_FULL_CODE5.sh

# Stage 4: Populus pseudo-testcross SNPs + 100 F1 N-masked WGS + 4-haplotype LOTO-EM phasing
bash pipelines/scinet_ceres/stage4_populus_phasing/START_FULL_CODE6.sh
```

## Staging Upstream Exports for Downstream Python Scripts

After all four stages finish with `STATUS=COMPLETE`, unpack their export archives into `$PLANT_ALLELE_DOSAGE_DIR/data/` so that `src/grapevine/` and `src/populus/` resolve every upstream input directly:

```bash
export PLANT_ALLELE_DOSAGE_DIR=/path/to/plant-allele-dosage

mkdir -p "$PLANT_ALLELE_DOSAGE_DIR/data/ceres_v1.0.2/pkg_ref" \
         "$PLANT_ALLELE_DOSAGE_DIR/data/ceres_code4_nmask_v1.0.0" \
         "$PLANT_ALLELE_DOSAGE_DIR/data/ceres_code5_populus_v1.0.0" \
         "$PLANT_ALLELE_DOSAGE_DIR/data/ceres_code6_populus_phasing_v1.1.0"

unzip -o "$PROJECT_ROOT/runs/CODE3_CERES_v1.0.2/exports/CODE3_CERES_Grape72_WGS_v1.0.2_full_REVIEW.zip" \
      -d "$PLANT_ALLELE_DOSAGE_DIR/data/ceres_v1.0.2"
cp -f "$PROJECT_ROOT/runs/CODE3_CERES_v1.0.2/ref/Vitis_vinifera.12X.52.gtf.gz" \
      "$PLANT_ALLELE_DOSAGE_DIR/data/ceres_v1.0.2/pkg_ref/"
cp -f "$PLANT_ALLELE_DOSAGE_DIR/pipelines/scinet_ceres/stage1_vitis_standard/meta/vitis_12x_dna_gene_manifest.tsv.gz" \
      "$PLANT_ALLELE_DOSAGE_DIR/data/ceres_v1.0.2/pkg_ref/"

unzip -o "$PROJECT_ROOT/runs/CODE4_CERES_Nmask_v1.0.0/exports/CODE4_CERES_Tempranillo36_Nmask_v1.0.0_full_REVIEW.zip" \
      -d "$PLANT_ALLELE_DOSAGE_DIR/data/ceres_code4_nmask_v1.0.0"

unzip -o "$PROJECT_ROOT/runs/CODE5_CERES_Populus_v1.0.0/exports/CODE5_CERES_Populus_Validation_v1.0.0_full_REVIEW.zip" \
      -d "$PLANT_ALLELE_DOSAGE_DIR/data/ceres_code5_populus_v1.0.0"

unzip -o "$PROJECT_ROOT/runs/CODE6_CERES_Populus_Phasing_v1.0.0/exports/CODE6_CERES_Populus_Haplotype_Phasing_v1.0.0_full_REVIEW.zip" \
      -d "$PLANT_ALLELE_DOSAGE_DIR/data/ceres_code6_populus_phasing_v1.1.0"
```

"""Build or validate the frozen Populus trichocarpa (Pop_tri_v4) functional annotation table
(`data/ref_annotations/populus_v4_ensembl_go_desc.tsv.gz`) combining UniProtKB protein names
and GO IDs (taxon 3694) with Ensembl Plants release 63 UniProt cross-references.

By default, verifies the frozen table bundled in `data/ref_annotations/populus_v4_ensembl_go_desc.tsv.gz`.
Pass `--fetch-remote` (or delete the frozen file) to rebuild directly from Ensembl Plants
release 63 FTP and the UniProtKB REST stream (requires `data/ceres_code5_populus_v1.0.0/ref_qc/pop_tri_v4_genes.tsv.gz`).
"""
from __future__ import annotations

import os
import re
import shutil
import sys
import urllib.request
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(REPO_ROOT)))
ANN_DIR = PROJ / "data" / "ref_annotations"
ANN_DIR.mkdir(parents=True, exist_ok=True)
OUT = ANN_DIR / "populus_v4_ensembl_go_desc.tsv.gz"
UNI_CACHE = ANN_DIR / "uniprot_populus_trichocarpa_3694.tsv.gz"
ENS_UNI = ANN_DIR / "Populus_trichocarpa.Pop_tri_v4.63.uniprot.tsv.gz"
ENS_TSV_DIR = "https://ftp.ebi.ac.uk/ensemblgenomes/pub/release-63/plants/tsv/populus_trichocarpa/"
REQUIRED_COLS = ["gene_id", "uniprot_acc", "protein_name", "go_ids", "go_terms", "description"]


def fetch_ensembl_uniprot(dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 10_000:
        print(f"[CACHE] {dest.name} ({dest.stat().st_size:,} bytes)")
        return
    html = urllib.request.urlopen(ENS_TSV_DIR, timeout=30).read().decode("utf-8", errors="ignore")
    matches = [m for m in re.findall(r'href="([^"]+\.gz)"', html) if re.search(r"uniprot\.tsv\.gz$", m)]
    if not matches:
        raise RuntimeError(f"No uniprot.tsv.gz found under {ENS_TSV_DIR}")
    url = ENS_TSV_DIR + matches[0]
    print(f"[FETCH] {url} -> {dest.name}")
    urllib.request.urlretrieve(url, dest)
    print(f"  saved {dest.stat().st_size:,} bytes")


def fetch_uniprot_taxon3694(dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 100_000:
        print(f"[CACHE] {dest.name} ({dest.stat().st_size / 1e6:.2f} MB)")
        return
    url = (
        "https://rest.uniprot.org/uniprotkb/stream?"
        "query=organism_id:3694&format=tsv&compressed=true&"
        "fields=accession,protein_name,gene_names,go_id,go_c,go_f,go_p,xref_ensemblplants"
    )
    print(f"[FETCH] UniProtKB organism_id:3694 -> {dest.name}")
    urllib.request.urlretrieve(url, dest)
    print(f"  saved {dest.stat().st_size / 1e6:.2f} MB")


def main() -> None:
    fetch_remote = "--fetch-remote" in sys.argv
    bundled = REPO_ROOT / "data" / "ref_annotations" / "populus_v4_ensembl_go_desc.tsv.gz"
    if not fetch_remote:
        if not OUT.exists() and bundled.exists():
            shutil.copy2(bundled, OUT)
        if OUT.exists() and OUT.stat().st_size > 100_000:
            df = pd.read_csv(OUT, sep="\t", dtype=str).fillna("")
            missing_cols = [c for c in REQUIRED_COLS if c not in df.columns]
            if missing_cols:
                raise ValueError(f"Annotation table {OUT} is missing columns: {missing_cols}")
            print(f"[OK] Frozen Populus functional annotation table verified: {OUT} ({len(df):,} genes)")
            return

    fetch_uniprot_taxon3694(UNI_CACHE)
    fetch_ensembl_uniprot(ENS_UNI)

    u = pd.read_csv(UNI_CACHE, sep="\t", dtype=str).fillna("")
    acc_info = {}
    for row in u.itertuples(index=False):
        acc, pname, gnames, go_id = row[0], row[1], row[2], row[3]
        go_all = "; ".join(x for x in [row[4], row[5], row[6]] if x)
        acc_info[acc] = (pname, gnames, go_id, go_all)

    ens_uni = pd.read_csv(ENS_UNI, sep="\t", dtype=str).fillna("")
    gid_to_acc: dict[str, str] = {}
    for row in ens_uni.itertuples(index=False):
        gid, acc, db = row.gene_stable_id, row.xref, row.db_name
        if acc not in acc_info:
            continue
        if gid not in gid_to_acc or "SWISSPROT" in db.upper():
            gid_to_acc[gid] = acc

    genes_p = PROJ / "data" / "ceres_code5_populus_v1.0.0" / "ref_qc" / "pop_tri_v4_genes.tsv.gz"
    if not genes_p.exists():
        raise FileNotFoundError(f"Missing Pop_tri_v4 gene manifest required for remote rebuild: {genes_p}")
    genes_v4 = pd.read_csv(genes_p, sep="\t")
    v4_set = set(genes_v4["gene_id"])
    base_to_v4 = {}
    for gid in v4_set:
        base_to_v4[gid] = gid
        if gid.endswith(".v4.1"):
            b = gid[:-5]
            base_to_v4[b] = gid
            base_to_v4[b.upper()] = gid
            base_to_v4[b.replace("Potri.", "POPTR_").upper()] = gid

    for row in u.itertuples(index=False):
        acc, gnames, ens_x = row[0], row[2], row[7]
        tokens = []
        for tok in ens_x.replace(";", " ").split():
            tokens.append(tok.strip())
            if "." in tok:
                parts = tok.split(".")
                if len(parts) >= 2:
                    tokens.append(f"{parts[0]}.{parts[1]}.v4.1")
                    tokens.append(f"{parts[0]}.{parts[1]}")
        for tok in gnames.replace(";", " ").split():
            tokens.append(tok.strip().upper())
        for tok in tokens:
            gid = base_to_v4.get(tok)
            if gid and gid not in gid_to_acc:
                gid_to_acc[gid] = acc

    rows = []
    for gid in sorted(v4_set):
        acc = gid_to_acc.get(gid, "")
        if acc and acc in acc_info:
            pname, gnames, go_id, go_all = acc_info[acc]
            rows.append({
                "gene_id": gid,
                "uniprot_acc": acc,
                "protein_name": pname,
                "go_ids": go_id,
                "go_terms": go_all,
                "description": f"{pname} | {go_all}" if go_all else pname,
            })
        else:
            rows.append({
                "gene_id": gid, "uniprot_acc": "", "protein_name": "",
                "go_ids": "", "go_terms": "", "description": "",
            })
    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT, sep="\t", index=False)
    print(f"Saved rebuilt Populus annotation table: {OUT} ({len(out_df):,} genes)")


if __name__ == "__main__":
    main()

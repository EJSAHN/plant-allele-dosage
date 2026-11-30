"""Annotate all 126 WGS-confirmed grapevine hemizygous genes using version-matched
Ensembl Plants Release 52 (Vitis_vinifera.12X.52) gene symbols, descriptions, and UniProt xrefs.

By default, uses the frozen lookup table bundled at
`data/ref_annotations/vitis_12x_ensembl52_gene_annotations.tsv.gz`.
Pass `--fetch-remote` (or remove the frozen file) to rebuild the lookup directly from
Ensembl Plants Release 52 FTP (`Vitis_vinifera.12X.52.pep.all.fa.gz` and `uniprot.tsv.gz`).
"""
from __future__ import annotations

import gzip
import os
import re
import sys
import urllib.request
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(REPO_ROOT)))
ANN_DIR = PROJ / "data" / "ref_annotations"
ANN_DIR.mkdir(parents=True, exist_ok=True)
RES = PROJ / "results"

PEP_DIR = "https://ftp.ebi.ac.uk/ensemblgenomes/pub/release-52/plants/fasta/vitis_vinifera/pep/"
TSV_DIR = "https://ftp.ebi.ac.uk/ensemblgenomes/pub/release-52/plants/tsv/vitis_vinifera/"


def resolve_url(dir_url: str, pattern: str) -> str:
    html = urllib.request.urlopen(dir_url, timeout=30).read().decode("utf-8", errors="ignore")
    matches = [m for m in re.findall(r'href="([^"]+\.gz)"', html) if re.search(pattern, m)]
    if not matches:
        raise RuntimeError(f"No match for {pattern} in {dir_url}")
    return dir_url + matches[0]


def fetch_if_missing(dir_url: str, pattern: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"[CACHE] {dest.name} ({dest.stat().st_size:,} bytes)")
        return
    url = resolve_url(dir_url, pattern)
    print(f"[FETCH] {url} -> {dest.name}")
    urllib.request.urlretrieve(url, dest)
    print(f"  saved {dest.stat().st_size:,} bytes")


def build_ensembl52_lookup(ann_dir: Path) -> pd.DataFrame:
    pep_gz = ann_dir / "Vitis_vinifera.12X.52.pep.all.fa.gz"
    uni_gz = ann_dir / "Vitis_vinifera.12X.52.uniprot.tsv.gz"
    fetch_if_missing(PEP_DIR, r"pep\.all\.fa\.gz$", pep_gz)
    try:
        fetch_if_missing(TSV_DIR, r"uniprot\.tsv\.gz$", uni_gz)
    except Exception as e:
        print(f"[WARN] UniProt TSV fetch skipped: {e}")

    gene_ann: dict[str, dict[str, str]] = {}
    re_gene = re.compile(r"gene:(\S+)")
    re_sym = re.compile(r"gene_symbol:(\S+)")
    re_desc = re.compile(r"description:(.+)$")
    with gzip.open(pep_gz, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            mg = re_gene.search(line)
            if not mg:
                continue
            gid = mg.group(1)
            ms = re_sym.search(line)
            md = re_desc.search(line.strip())
            sym = ms.group(1) if ms else ""
            desc = md.group(1).strip() if md else ""
            if gid not in gene_ann or (not gene_ann[gid]["ensembl52_description"] and desc):
                gene_ann[gid] = {"gene_symbol": sym, "ensembl52_description": desc}
    print(f"Parsed Ensembl Plants 52 pep headers for {len(gene_ann):,} unique genes.")

    uni_map: dict[str, str] = {}
    if uni_gz.exists() and uni_gz.stat().st_size > 1000:
        with gzip.open(uni_gz, "rt", encoding="utf-8", errors="ignore") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            ix_g = hdr.index("gene_stable_id")
            ix_x = hdr.index("xref")
            ix_db = hdr.index("db_name")
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) <= max(ix_g, ix_x, ix_db):
                    continue
                gid, acc, db = p[ix_g], p[ix_x], p[ix_db]
                if gid not in uni_map or "SWISSPROT" in db.upper():
                    uni_map[gid] = f"{acc} ({db})"
        print(f"Parsed UniProt xrefs for {len(uni_map):,} unique genes.")

    ann_df = pd.DataFrame([
        {
            "gene_id": g,
            "gene_symbol": d["gene_symbol"],
            "ensembl52_description": d["ensembl52_description"],
            "uniprot_xref": uni_map.get(g, ""),
        }
        for g, d in sorted(gene_ann.items())
    ])
    out_p = ann_dir / "vitis_12x_ensembl52_gene_annotations.tsv.gz"
    ann_df.to_csv(out_p, sep="\t", index=False)
    print(f"Saved {out_p}")
    return ann_df


def load_or_build_lookup(fetch_remote: bool = False) -> pd.DataFrame:
    local_p = ANN_DIR / "vitis_12x_ensembl52_gene_annotations.tsv.gz"
    bundled_p = REPO_ROOT / "data" / "ref_annotations" / "vitis_12x_ensembl52_gene_annotations.tsv.gz"
    if not fetch_remote:
        for cand in (local_p, bundled_p):
            if cand.exists() and cand.stat().st_size > 1000:
                print(f"[CACHE] Using frozen Ensembl Plants 52 annotations: {cand}")
                return pd.read_csv(cand, sep="\t", dtype=str).fillna("")
    return build_ensembl52_lookup(ANN_DIR)


def main() -> None:
    fetch_remote = "--fetch-remote" in sys.argv
    ann_df = load_or_build_lookup(fetch_remote=fetch_remote)
    sym_map = dict(zip(ann_df["gene_id"], ann_df["gene_symbol"]))
    desc_map = dict(zip(ann_df["gene_id"], ann_df["ensembl52_description"]))
    uni_map = dict(zip(ann_df["gene_id"], ann_df["uniprot_xref"]))

    master_p = RES / "tempranillo_126_hemizygous_master_annotated.csv"
    master = pd.read_csv(master_p)
    master["gene_symbol"] = master["gene_id"].map(lambda g: sym_map.get(g, ""))
    master["ensembl52_description"] = master["gene_id"].map(lambda g: desc_map.get(g, ""))
    master["uniprot_xref"] = master["gene_id"].map(lambda g: uni_map.get(g, ""))
    master.to_csv(master_p, index=False)
    print(f"Annotated {len(master)} hemizygous genes in {master_p} (Ensembl Plants release 52).")

    desc_low = master["ensembl52_description"].fillna("").str.lower()
    print("\n=== FUNCTIONAL CLASS CHECK ACROSS 126 HEMIZYGOUS GENES ===")
    for cname, pat in [
        ("Ribosomal/Translation", r"ribosom|translation|elongation factor"),
        ("Transcription factor/MYB/bHLH/WRKY", r"transcription|myb|zinc finger|bhlh|wrky|homeobox|nac "),
        ("Kinase/Signaling", r"kinase|phosphatase|gtpase|receptor"),
        ("Transporter/Channel", r"transport|channel|permease|abc |mate "),
        ("Metabolic enzyme (transferase/synthase/oxidoreductase)", r"transferase|synthase|reductase|dehydrogenase|oxidase|cytochrome p450|hydrolase"),
    ]:
        sub = master[desc_low.str.contains(pat, regex=True)]
        sub_c = sub.dropna(subset=["cis_comp_C"])
        c_str = f"n_phased={len(sub_c):2d} med C_g={sub_c['cis_comp_C'].median():.3f}" if len(sub_c) > 0 else "n_phased=0"
        print(f"  {cname:55s}: n={len(sub):2d} | med TB/TT={sub['ratio_c4'].median():.3f} | {c_str}")


if __name__ == "__main__":
    main()

"""Prepare matched Ensembl Plants release-52 FASTA + GTF atomically, enforce exact 33/33
sequence & 30,661-gene concordance, and extract HISAT2 splice sites.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

EXPECTED_FA_GZ_SHA256 = "9b839b41d507cdbe35d2ddf645d9391798a8615fdab60afd8085d4628fa52b9f"
EXPECTED_GTF_GZ_SHA256 = "6d521d23ebc64b94c4e38ec115dc810b0e8eff35cc16a26152c6d27b22fe319b"
EXPECTED_GTF_SEQS = 33
EXPECTED_GTF_GENES = 30661


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def decompress_fasta_atomic(fa_gz: Path, out_fa: Path):
    tmp_fa = out_fa.with_suffix(".fa.tmp")
    with gzip.open(fa_gz, "rt", encoding="ascii") as fin, tmp_fa.open("w", encoding="ascii", buffering=4 << 20) as fout:
        for line in fin:
            if line.startswith(">"):
                fout.write(f">{line[1:].split()[0]}\n")
            else:
                fout.write(line)
    os.replace(tmp_fa, out_fa)


def decompress_gtf_atomic(gtf_gz: Path, out_gtf: Path):
    tmp_gtf = out_gtf.with_suffix(".gtf.tmp")
    with gzip.open(gtf_gz, "rt", encoding="utf-8") as fin, tmp_gtf.open("w", encoding="utf-8", buffering=4 << 20) as fout:
        for line in fin:
            fout.write(line)
    os.replace(tmp_gtf, out_gtf)


def audit_concordance(out_fa: Path, out_gtf: Path, fai_path: Path, enforce_full_counts: bool):
    fa_lens = {}
    for line in fai_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        p = line.split("\t")
        fa_lens[p[0]] = int(p[1])

    gtf_seqs = set()
    missing_seqs = set()
    n_genes_total = 0
    n_genes_unmatched = 0
    n_oob = 0
    re_tid = re.compile(r'transcript_id "([^"]+)"')
    tx_exons = {}

    with out_gtf.open("r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            ch, feat, s1, e1, strand, attrs = cols[0], cols[2], int(cols[3]), int(cols[4]), cols[6], cols[8]
            gtf_seqs.add(ch)
            if ch not in fa_lens:
                missing_seqs.add(ch)
                if feat == "gene":
                    n_genes_total += 1
                    n_genes_unmatched += 1
                continue
            if feat == "gene":
                n_genes_total += 1
            if e1 > fa_lens[ch] or s1 < 1:
                n_oob += 1
            if feat == "exon":
                m = re_tid.search(attrs)
                if m:
                    tx_exons.setdefault(m.group(1), (ch, strand, []))[2].append((s1 - 1, e1 - 1))

    count_ok = True
    if enforce_full_counts:
        count_ok = (len(gtf_seqs) == EXPECTED_GTF_SEQS and n_genes_total == EXPECTED_GTF_GENES)

    qc = {
        "n_fasta_seqs": len(fa_lens),
        "n_gtf_seqs": len(gtf_seqs),
        "n_gtf_seqs_matched": len(gtf_seqs) - len(missing_seqs),
        "missing_gtf_seqs": sorted(missing_seqs),
        "n_gtf_genes_total": n_genes_total,
        "n_gtf_genes_unmatched": n_genes_unmatched,
        "n_features_out_of_bounds": n_oob,
        "enforce_full_counts": enforce_full_counts,
        "expected_gtf_seqs": EXPECTED_GTF_SEQS if enforce_full_counts else None,
        "expected_gtf_genes": EXPECTED_GTF_GENES if enforce_full_counts else None,
        "concordance_pass": (len(missing_seqs) == 0 and n_genes_unmatched == 0 and n_oob == 0 and count_ok),
    }
    return qc, tx_exons


def main():
    ref_dir = Path(sys.argv[1])
    skip_sha = "--skip-sha" in sys.argv[2:]
    force_rebuild = "--force" in sys.argv[2:]
    fa_gz = ref_dir / "Vitis_vinifera.12X.dna.toplevel.fa.gz"
    gtf_gz = ref_dir / "Vitis_vinifera.12X.52.gtf.gz"

    if not fa_gz.is_file() or not gtf_gz.is_file():
        sys.exit(f"ERROR: Missing reference gz files in {ref_dir}")

    if not skip_sha:
        fa_sha = sha256_file(fa_gz)
        gtf_sha = sha256_file(gtf_gz)
        if fa_sha != EXPECTED_FA_GZ_SHA256:
            sys.exit(f"ERROR: Ensembl FASTA SHA-256 mismatch: got {fa_sha}, expected {EXPECTED_FA_GZ_SHA256}")
        if gtf_sha != EXPECTED_GTF_GZ_SHA256:
            sys.exit(f"ERROR: Ensembl GTF SHA-256 mismatch: got {gtf_sha}, expected {EXPECTED_GTF_GZ_SHA256}")
        print(f"SHA-256 verified OK: FASTA={fa_sha[:12]}..., GTF={gtf_sha[:12]}...")

    out_fa = ref_dir / "vitis_12x_ensembl52.fa"
    out_gtf = ref_dir / "Vitis_vinifera.12X.52.gtf"
    fai_path = ref_dir / "vitis_12x_ensembl52.fa.fai"
    enforce_full = not skip_sha

    # If existing files exist, audit first; if truncated/stale (e.g. from interrupted prior run), cleanly re-decompress
    need_decomp = force_rebuild or (not out_fa.is_file()) or (not out_gtf.is_file()) or (not fai_path.is_file())
    if not need_decomp:
        qc_pre, _ = audit_concordance(out_fa, out_gtf, fai_path, enforce_full_counts=enforce_full)
        if not qc_pre["concordance_pass"]:
            print("[WARN] Existing decompressed FASTA/GTF failed concordance check; re-decompressing cleanly from verified .gz...")
            need_decomp = True

    if need_decomp:
        decompress_fasta_atomic(fa_gz, out_fa)
        decompress_gtf_atomic(gtf_gz, out_gtf)
        fai_path.unlink(missing_ok=True)
        subprocess.run(["samtools", "faidx", str(out_fa)], check=True)
        print(f"Decompressed atomically: FASTA={out_fa.stat().st_size/1e6:.1f} MB, GTF={out_gtf.stat().st_size/1e6:.1f} MB")

    qc, tx_exons = audit_concordance(out_fa, out_gtf, fai_path, enforce_full_counts=enforce_full)
    (ref_dir / "ref_concordance_qc.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")
    print("REF_CONCORDANCE_QC:", json.dumps(qc))
    if not qc["concordance_pass"]:
        sys.exit("ERROR: GTF-vs-FASTA concordance check FAILED! Aborting before indexing.")

    # Atomic splice-site extraction
    out_ss = ref_dir / "splicesites.txt"
    tmp_ss = out_ss.with_suffix(".txt.tmp")
    sites = set()
    for ch, strand, exs in tx_exons.values():
        if len(exs) < 2:
            continue
        exs.sort()
        for i in range(1, len(exs)):
            le, rs = exs[i - 1][1], exs[i][0]
            if rs - le > 5:
                sites.add((ch, le, rs, strand))
    with tmp_ss.open("w", encoding="utf-8") as fout:
        for ch, le, rs, st in sorted(sites):
            fout.write(f"{ch}\t{le}\t{rs}\t{st}\n")
    os.replace(tmp_ss, out_ss)
    print(f"Extracted {len(sites):,} unique splice sites -> {out_ss}")


if __name__ == "__main__":
    main()

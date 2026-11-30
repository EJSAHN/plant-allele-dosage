"""Prepare matched Ensembl Plants release-60 Populus trichocarpa (Pop_tri_v4) FASTA + GTF,
enforce concordance across all 19 chromosomes & 34,699 genes, extract splice sites, unique-gene
exons, padded exon BED, gene manifest, and 100-kb / 500-kb genomic windows.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

EXPECTED_GTF_GZ_SHA256 = "f03d6d488e22576e78574e3c48df7ab7fd339f6708d48c509d194fb8b5261c1d"
MAIN_CHRS = [str(i) for i in range(1, 20)]
MAIN_CHR_SET = set(MAIN_CHRS)
EXPECTED_MAIN_GENES = 34488
EXPECTED_TOTAL_GENES = 34699


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def decompress_fasta_atomic(fa_gz: Path, out_fa: Path) -> None:
    tmp_fa = out_fa.with_suffix(".fa.tmp")
    with gzip.open(fa_gz, "rt", encoding="ascii") as fin, tmp_fa.open("w", encoding="ascii", buffering=4 << 20) as fout:
        for line in fin:
            if line.startswith(">"):
                fout.write(f">{line[1:].split()[0]}\n")
            else:
                fout.write(line)
    os.replace(tmp_fa, out_fa)


def decompress_gtf_atomic(gtf_gz: Path, out_gtf: Path) -> None:
    tmp_gtf = out_gtf.with_suffix(".gtf.tmp")
    with gzip.open(gtf_gz, "rt", encoding="utf-8") as fin, tmp_gtf.open("w", encoding="utf-8", buffering=4 << 20) as fout:
        for line in fin:
            fout.write(line)
    os.replace(tmp_gtf, out_gtf)


def merge_intervals(iv_list: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not iv_list:
        return []
    iv_list = sorted(iv_list)
    out = [iv_list[0]]
    for s, e in iv_list[1:]:
        ps, pe = out[-1]
        if s <= pe:
            if e > pe:
                out[-1] = (ps, e)
        else:
            out.append((s, e))
    return out


def compute_unique_gene_exon_intervals(
    gene_exons_by_chr: dict[str, dict[str, list[tuple[int, int]]]]
) -> list[tuple[str, int, int, str]]:
    """Sweep-line partition returning sorted 0-based half-open intervals belonging to EXACTLY ONE gene."""
    unique_ivs: list[tuple[str, int, int, str]] = []
    for ch in MAIN_CHRS:
        gmap = gene_exons_by_chr.get(ch, {})
        events: list[tuple[int, int, str]] = []
        for gid, ivs in gmap.items():
            for s0, e0 in merge_intervals(ivs):
                events.append((s0, 1, gid))
                events.append((e0, -1, gid))
        events.sort(key=lambda x: (x[0], x[1]))
        active: set[str] = set()
        prev_pos: int | None = None
        i = 0
        n = len(events)
        while i < n:
            pos = events[i][0]
            if prev_pos is not None and pos > prev_pos and len(active) == 1:
                only_gid = next(iter(active))
                if unique_ivs and unique_ivs[-1][0] == ch and unique_ivs[-1][3] == only_gid and unique_ivs[-1][2] == prev_pos:
                    unique_ivs[-1] = (ch, unique_ivs[-1][1], pos, only_gid)
                else:
                    unique_ivs.append((ch, prev_pos, pos, only_gid))
            while i < n and events[i][0] == pos:
                _, delta, gid = events[i]
                if delta == 1:
                    active.add(gid)
                else:
                    active.discard(gid)
                i += 1
            prev_pos = pos
    return unique_ivs


def main() -> None:
    ref_dir = Path(sys.argv[1])
    skip_sha = "--skip-sha" in sys.argv[2:]
    force_rebuild = "--force" in sys.argv[2:]

    fa_gz = ref_dir / "Populus_trichocarpa.Pop_tri_v4.dna.toplevel.fa.gz"
    gtf_gz = ref_dir / "Populus_trichocarpa.Pop_tri_v4.60.gtf.gz"
    if not fa_gz.is_file() or not gtf_gz.is_file():
        sys.exit(f"ERROR: Missing FASTA or GTF gz in {ref_dir}")

    if not skip_sha:
        gtf_sha = sha256_file(gtf_gz)
        if gtf_sha != EXPECTED_GTF_GZ_SHA256:
            sys.exit(f"ERROR: GTF SHA-256 mismatch: got {gtf_sha}, expected {EXPECTED_GTF_GZ_SHA256}")
        fa_sha = sha256_file(fa_gz)
        print(f"Verified GTF SHA-256={gtf_sha[:12]}... | FASTA SHA-256={fa_sha[:12]}...")

    out_fa = ref_dir / "pop_tri_v4_ensembl60.fa"
    out_gtf = ref_dir / "Populus_trichocarpa.Pop_tri_v4.60.gtf"
    fai_path = ref_dir / "pop_tri_v4_ensembl60.fa.fai"

    if force_rebuild or not out_fa.is_file() or not out_gtf.is_file() or not fai_path.is_file():
        decompress_fasta_atomic(fa_gz, out_fa)
        decompress_gtf_atomic(gtf_gz, out_gtf)
        fai_path.unlink(missing_ok=True)
        subprocess.run(["samtools", "faidx", str(out_fa)], check=True)
        print(f"Decompressed atomically: FASTA={out_fa.stat().st_size/1e6:.1f} MB, GTF={out_gtf.stat().st_size/1e6:.1f} MB")

    fa_lens: dict[str, int] = {}
    for line in fai_path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            p = line.split("\t")
            fa_lens[p[0]] = int(p[1])

    re_gid = re.compile(r'gene_id "([^"]+)"')
    re_tid = re.compile(r'transcript_id "([^"]+)"')
    re_bt = re.compile(r'gene_biotype "([^"]+)"')
    re_gn = re.compile(r'gene_name "([^"]+)"')

    gtf_seqs: set[str] = set()
    missing_seqs: set[str] = set()
    n_oob = 0
    genes: dict[str, list] = {}
    gene_exons_all: dict[str, list[tuple[int, int]]] = defaultdict(list)
    gene_exons_main: dict[str, dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    tx_exons: dict[str, tuple[str, str, list[tuple[int, int]]]] = {}

    with out_gtf.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            ch, feat, s1, e1, strand, attrs = cols[0], cols[2], int(cols[3]), int(cols[4]), cols[6], cols[8]
            gtf_seqs.add(ch)
            if ch not in fa_lens:
                missing_seqs.add(ch)
                continue
            if s1 < 1 or e1 > fa_lens[ch]:
                n_oob += 1
            if feat == "gene":
                mg = re_gid.search(attrs)
                if mg:
                    gid = mg.group(1)
                    bt = re_bt.search(attrs)
                    gn = re_gn.search(attrs)
                    genes[gid] = [gid, ch, s1, e1, strand, bt.group(1) if bt else "unknown", gn.group(1) if gn else ""]
            elif feat == "exon":
                mg = re_gid.search(attrs)
                if mg:
                    gid = mg.group(1)
                    gene_exons_all[gid].append((s1 - 1, e1))
                    if ch in MAIN_CHR_SET:
                        gene_exons_main[ch][gid].append((s1 - 1, e1))
                mt = re_tid.search(attrs)
                if mt:
                    tx_exons.setdefault(mt.group(1), (ch, strand, []))[2].append((s1 - 1, e1 - 1))

    n_total_genes = len(genes)
    n_main_genes = sum(1 for g in genes.values() if g[1] in MAIN_CHR_SET)
    main_present = [ch for ch in MAIN_CHRS if ch in fa_lens]

    # 1. Splice sites for HISAT2
    sites: set[tuple[str, int, int, str]] = set()
    for ch, strand, exs in tx_exons.values():
        if len(exs) < 2:
            continue
        exs.sort()
        for i in range(1, len(exs)):
            le, rs = exs[i - 1][1], exs[i][0]
            if rs - le > 5:
                sites.add((ch, le, rs, strand))
    ss_tmp = ref_dir / "splicesites.txt.tmp"
    with ss_tmp.open("w", encoding="utf-8", newline="\n") as fout:
        for ch, le, rs, st in sorted(sites):
            fout.write(f"{ch}\t{le}\t{rs}\t{st}\n")
    os.replace(ss_tmp, ref_dir / "splicesites.txt")

    # 2. Gene manifest (all genes, with merged exon bp)
    gm_tmp = ref_dir / "pop_tri_v4_genes.tsv.gz.tmp"
    with gzip.open(gm_tmp, "wt", encoding="utf-8", newline="\n") as fout:
        fout.write("gene_id\tchrom\tstart\tend\tstrand\tbiotype\tgene_name\tmerged_exon_bp\n")
        for gid in sorted(genes, key=lambda k: (0 if genes[k][1] in MAIN_CHR_SET else 1, int(genes[k][1]) if genes[k][1].isdigit() else 999, genes[k][1], genes[k][2], k)):
            row = genes[gid]
            ex_bp = sum(e - s for s, e in merge_intervals(gene_exons_all.get(gid, [])))
            fout.write("\t".join([row[0], row[1], str(row[2]), str(row[3]), row[4], row[5], row[6], str(ex_bp)]) + "\n")
    os.replace(gm_tmp, ref_dir / "pop_tri_v4_genes.tsv.gz")

    # 3. Unique-gene exonic intervals on chr 1-19 + padded exon BED (for INDEL calling)
    unique_ivs = compute_unique_gene_exon_intervals(gene_exons_main)
    ue_tmp = ref_dir / "pop_tri_v4_exons_chr1_19_unique.tsv.gz.tmp"
    with gzip.open(ue_tmp, "wt", encoding="utf-8", newline="\n") as fout:
        fout.write("chrom\tstart0\tend0\tgene_id\n")
        for ch, s0, e0, gid in unique_ivs:
            fout.write(f"{ch}\t{s0}\t{e0}\t{gid}\n")
    os.replace(ue_tmp, ref_dir / "pop_tri_v4_exons_chr1_19_unique.tsv.gz")

    pad_tmp = ref_dir / "pop_tri_v4_exons_chr1_19_pad100.bed.tmp"
    with pad_tmp.open("w", encoding="utf-8", newline="\n") as fout:
        for ch in MAIN_CHRS:
            if ch not in fa_lens:
                continue
            L = fa_lens[ch]
            raw = [(max(0, s0 - 100), min(L, e0 + 100)) for ivs in gene_exons_main.get(ch, {}).values() for s0, e0 in ivs]
            for s0, e0 in merge_intervals(raw):
                fout.write(f"{ch}\t{s0}\t{e0}\n")
    os.replace(pad_tmp, ref_dir / "pop_tri_v4_exons_chr1_19_pad100.bed")

    # 4. Exact 100-kb and 500-kb genomic bin definitions across chr 1-19
    for bsz, tag in [(100_000, "100k"), (500_000, "500k")]:
        btmp = ref_dir / f"pop_tri_v4_bins{tag}.bed.tmp"
        with btmp.open("w", encoding="utf-8", newline="\n") as fout:
            for ch in MAIN_CHRS:
                if ch not in fa_lens:
                    continue
                L = fa_lens[ch]
                idx = 0
                for s0 in range(0, L, bsz):
                    e0 = min(L, s0 + bsz)
                    fout.write(f"{ch}\t{s0}\t{e0}\t{ch}:{idx}\n")
                    idx += 1
        os.replace(btmp, ref_dir / f"pop_tri_v4_bins{tag}.bed")

    enforce_full = not skip_sha
    ok = (
        len(missing_seqs) == 0
        and n_oob == 0
        and (not enforce_full or (len(main_present) == 19 and n_main_genes == EXPECTED_MAIN_GENES and n_total_genes == EXPECTED_TOTAL_GENES))
    )
    qc = {
        "n_fasta_seqs": len(fa_lens),
        "n_main_chrs_present": len(main_present),
        "main_chr_lengths": {ch: fa_lens[ch] for ch in main_present},
        "n_gtf_seqs": len(gtf_seqs),
        "missing_gtf_seqs": sorted(missing_seqs),
        "n_features_oob": n_oob,
        "n_total_genes": n_total_genes,
        "n_main_chr_genes": n_main_genes,
        "n_unique_exon_intervals": len(unique_ivs),
        "n_unique_exon_genes": len({x[3] for x in unique_ivs}),
        "n_splice_sites": len(sites),
        "concordance_pass": ok,
    }
    (ref_dir / "ref_concordance_qc.json").write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
    print("REF_CONCORDANCE_QC:", json.dumps({k: v for k, v in qc.items() if k != "main_chr_lengths"}))
    if not ok:
        sys.exit("ERROR: Pop_tri_v4 FASTA-vs-GTF concordance FAILED!")


if __name__ == "__main__":
    main()

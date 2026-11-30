"""Create N-masked Ensembl 12X.52 FASTA (identical 33 seqs & lengths; masks WGS SNPs on chr 1,2,5,9 to 'N')."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path


def read_mask_positions(wgs_snp_beds: list[Path], code3_ase_gz: Path) -> tuple[dict[str, set[int]], int]:
    """Load 1-based SNP positions from chr1/2/5/9 WGS calls AND union with all 201,282 CODE3 primary sites."""
    mask: dict[str, set[int]] = defaultdict(set)
    for p in wgs_snp_beds:
        if not p.exists():
            continue
        with p.open("r", encoding="utf-8") as fh:
            for line in fh:
                if not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                ch, pos = parts[0], int(parts[1])
                mask[ch].add(pos)

    n_code3 = 0
    with gzip.open(code3_ase_gz, "rt", encoding="utf-8") as fh:
        _ = fh.readline()  # header
        for line in fh:
            if not line.strip():
                continue
            parts = line.split("\t", 3)
            ch, pos = parts[0], int(parts[1])
            mask[ch].add(pos)
            n_code3 += 1
    return mask, n_code3


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-fasta", type=Path, required=True)
    ap.add_argument("--out-fasta", type=Path, required=True)
    ap.add_argument("--qc-json", type=Path, required=True)
    ap.add_argument("--code3-ase-gz", type=Path, required=True)
    ap.add_argument("--snp-pos-files", type=Path, nargs="+", required=True)
    args = ap.parse_args()

    mask_pos, n_code3_sites = read_mask_positions(args.snp_pos_files, args.code3_ase_gz)

    seq_lens_in: dict[str, int] = {}
    seq_lens_out: dict[str, int] = {}
    masked_per_chr: dict[str, int] = defaultdict(int)
    out_of_bounds = 0
    sha = hashlib.sha256()

    def flush_seq(fout, name: str, header_line: str, chunks: list[str]) -> None:
        nonlocal out_of_bounds
        seq = "".join(chunks)
        seq_lens_in[name] = len(seq)
        arr = bytearray(seq.encode("ascii"))
        pos_set = mask_pos.get(name)
        if pos_set:
            L = len(arr)
            n_m = 0
            for p1 in pos_set:
                idx = p1 - 1
                if 0 <= idx < L:
                    if arr[idx] != 78 and arr[idx] != 110:  # not already N/n
                        arr[idx] = 78  # 'N'
                    n_m += 1
                else:
                    out_of_bounds += 1
            masked_per_chr[name] = n_m
        seq_lens_out[name] = len(arr)
        hdr_b = (header_line + "\n").encode("ascii")
        fout.write(hdr_b)
        sha.update(hdr_b)
        for i in range(0, len(arr), 60):
            ln = bytes(arr[i:i + 60]) + b"\n"
            fout.write(ln)
            sha.update(ln)

    cur_name: str | None = None
    cur_hdr = ""
    chunks: list[str] = []
    args.out_fasta.parent.mkdir(parents=True, exist_ok=True)
    with args.in_fasta.open("r", encoding="utf-8") as fin, args.out_fasta.open("wb") as fout:
        for raw in fin:
            line = raw.rstrip("\r\n")
            if line.startswith(">"):
                if cur_name is not None:
                    flush_seq(fout, cur_name, cur_hdr, chunks)
                cur_hdr = line
                cur_name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if cur_name is not None:
            flush_seq(fout, cur_name, cur_hdr, chunks)

    total_masked = sum(masked_per_chr.values())
    lengths_identical = (seq_lens_in == seq_lens_out)
    ok = (
        len(seq_lens_out) == 33
        and lengths_identical
        and out_of_bounds == 0
        and n_code3_sites >= 200_000
        and total_masked >= n_code3_sites
    )
    qc = {
        "n_seqs": len(seq_lens_out),
        "lengths_identical_to_code3": lengths_identical,
        "out_of_bounds_mask_sites": out_of_bounds,
        "n_code3_primary_sites_enforced": n_code3_sites,
        "total_masked_positions": total_masked,
        "masked_per_chr": dict(sorted(masked_per_chr.items())),
        "nmask_fasta_sha256": sha.hexdigest(),
        "pass": ok,
    }
    args.qc_json.write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
    print("NMASK_QC:", json.dumps(qc))
    if not ok:
        sys.exit("ERROR: N-masked FASTA failed integrity checks!")


if __name__ == "__main__":
    main()

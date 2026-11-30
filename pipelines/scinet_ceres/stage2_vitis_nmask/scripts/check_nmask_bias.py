"""Immediate on-cluster audit of N-masked diploid reference-mapping bias & TB deletion RNA purity."""
from __future__ import annotations

import argparse
import gzip
import json
import statistics
from pathlib import Path


def parse_ad3(s: str) -> tuple[int, int, int]:
    if s == "0,0,0":
        return 0, 0, 0
    a, b, c = s.split(",")
    return int(a), int(b), int(c)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmask-ase-gz", type=Path, required=True)
    ap.add_argument("--meta-tsv", type=Path, required=True)
    ap.add_argument("--out-json", type=Path, required=True)
    args = ap.parse_args()

    tt_accs = []
    tb_accs = []
    with args.meta_tsv.open("r", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix_acc = hdr.index("run_accession")
        ix_tit = hdr.index("ena_sample_title")
        for line in fh:
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if p[ix_tit].startswith("TT"):
                tt_accs.append(p[ix_acc])
            elif p[ix_tit].startswith("TB"):
                tb_accs.append(p[ix_acc])

    ctrl_tt_ref_fracs = []
    ctrl_tb_ref_fracs = []
    hemi_tb_purities = []
    n_rows = 0

    with gzip.open(args.nmask_ase_gz, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        ix_wtt = ix["WGS_TT_SRR2895164"]
        ix_wtb = ix["WGS_TB_SRR2895165"]
        ix_tt = [ix[a] for a in tt_accs]
        ix_tb = [ix[a] for a in tb_accs]

        for line in fh:
            n_rows += 1
            p = line.rstrip("\n").split("\t")
            ch = p[0]
            pos = int(p[1])
            tt_gt, tb_gt = p[5], p[6]
            if tt_gt not in ("0/1", "1/0") or float(p[4]) < 30.0:
                continue
            wr, wa, wo = parse_ad3(p[ix_wtt])
            if (wr + wa) < 12 or not (0.25 <= wa / (wr + wa) <= 0.75):
                continue
            br, ba, bo = parse_ad3(p[ix_wtb])

            is_ctrl = (ch in ("1", "2", "5") and 1_000_000 <= pos <= 3_500_000)
            if is_ctrl and tb_gt in ("0/1", "1/0") and (br + ba) >= 12 and (0.25 <= ba / (br + ba) <= 0.75):
                tr = ta = 0
                for i in ix_tt:
                    r, a, _ = parse_ad3(p[i]); tr += r; ta += a
                if (tr + ta) >= 20:
                    ctrl_tt_ref_fracs.append(tr / (tr + ta))
                mr = ma = 0
                for i in ix_tb:
                    r, a, _ = parse_ad3(p[i]); mr += r; ma += a
                if (mr + ma) >= 20:
                    ctrl_tb_ref_fracs.append(mr / (mr + ma))
            elif (not is_ctrl) and (br + ba) >= 8:
                if tb_gt == "0/0" and ba / (br + ba) <= 0.02:
                    mr = ma = 0
                    for i in ix_tb:
                        r, a, _ = parse_ad3(p[i]); mr += r; ma += a
                    if (mr + ma) >= 20:
                        hemi_tb_purities.append(mr / (mr + ma))
                elif tb_gt == "1/1" and br / (br + ba) <= 0.02:
                    mr = ma = 0
                    for i in ix_tb:
                        r, a, _ = parse_ad3(p[i]); mr += r; ma += a
                    if (mr + ma) >= 20:
                        hemi_tb_purities.append(ma / (mr + ma))

    med_tt = statistics.median(ctrl_tt_ref_fracs) if ctrl_tt_ref_fracs else None
    med_tb = statistics.median(ctrl_tb_ref_fracs) if ctrl_tb_ref_fracs else None
    med_pur = statistics.median(hemi_tb_purities) if hemi_tb_purities else None
    qc = {
        "n_rows_checked": n_rows,
        "n_ctrl_sites_tt_ge20": len(ctrl_tt_ref_fracs),
        "n_ctrl_sites_tb_ge20": len(ctrl_tb_ref_fracs),
        "nmask_diploid_ctrl_tt_ref_frac_median": round(med_tt, 5) if med_tt is not None else None,
        "nmask_diploid_ctrl_tb_ref_frac_median": round(med_tb, 5) if med_tb is not None else None,
        "n_hemi_sites_tb_ge20": len(hemi_tb_purities),
        "nmask_hemi_tb_rna_purity_median": round(med_pur, 5) if med_pur is not None else None,
        "bias_reduced_pass": (med_tt is not None and 0.485 <= med_tt <= 0.515 and med_tb is not None and 0.485 <= med_tb <= 0.515),
    }
    args.out_json.write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
    print("NMASK_BIAS_QC:", json.dumps(qc))


if __name__ == "__main__":
    main()

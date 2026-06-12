#!/usr/bin/env python3
"""050: Post-WASP QC — verify WASP filtering results."""

import os
import pandas as pd
import pysam

from pipeline_config import (CFG, get_donors, bam_path, wasp_bam_path,
                              results_path, print_header, print_done)


def main():
    print_header("050: Post-WASP QC")
    OUT = results_path("postwasp_qc")
    donors = get_donors()
    print(f"Donors: {len(donors)}")

    records = []
    missing_wasp = []
    for d in donors:
        for mod in ["gex", "atac"]:
            orig = bam_path(d, mod)
            wasp = wasp_bam_path(d, mod)
            n_orig = pysam.AlignmentFile(orig, "rb").count() if orig and os.path.exists(orig) else 0
            wasp_exists = os.path.exists(wasp)
            n_wasp = pysam.AlignmentFile(wasp, "rb").count() if wasp_exists else 0
            pct = 100 * (n_orig - n_wasp) / n_orig if n_orig > 0 else 0
            records.append({
                "donor": d, "modality": mod,
                "reads_before": n_orig, "reads_after": n_wasp,
                "reads_removed": n_orig - n_wasp,
                "pct_removed": round(pct, 2),
                "wasp_exists": wasp_exists,
            })
            if not wasp_exists and orig:
                missing_wasp.append(f"{d}_{mod}")

    qc = pd.DataFrame(records)
    qc.to_csv(os.path.join(OUT, "wasp_qc.tsv"), sep="\t", index=False)

    for mod in ["gex", "atac"]:
        sub = qc[(qc["modality"] == mod) & qc["wasp_exists"]]
        if len(sub) > 0:
            print(f"{mod.upper()}: mean removal {sub['pct_removed'].mean():.1f}%, "
                  f"max {sub['pct_removed'].max():.1f}%, "
                  f"median {sub['pct_removed'].median():.1f}%")
        else:
            print(f"{mod.upper()}: no WASP BAMs found")

    all_exist = qc["wasp_exists"].all()
    print(f"All WASP BAMs exist: {all_exist}")
    if missing_wasp:
        print(f"  Missing: {', '.join(missing_wasp)}")

    print_done("050: Post-WASP QC", OUT)


if __name__ == "__main__":
    main()

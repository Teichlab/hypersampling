#!/usr/bin/env python3
"""030: BAM QC — check existence and read counts."""

import os
import pandas as pd
import pysam

from pipeline_config import (CFG, get_donors, bam_path, results_path,
                              print_header, print_done)


def main():
    print_header("030: BAM QC")
    OUT = results_path("bam_qc")
    donors = get_donors()
    print(f"Donors from BAM directory: {len(donors)}")

    records = []
    for d in donors:
        for mod in ["gex", "atac"]:
            bp = bam_path(d, mod)
            exists = bp is not None
            n = 0
            indexed = False
            if exists:
                if not os.path.exists(bp + ".bai"):
                    print(f"  Indexing {d}_{mod}.bam...")
                    pysam.index(bp)
                indexed = os.path.exists(bp + ".bai")
                n = pysam.AlignmentFile(bp, "rb").count()
            records.append({
                "donor": d, "modality": mod, "exists": exists,
                "indexed": indexed, "n_reads": n,
            })

    qc = pd.DataFrame(records)
    qc.to_csv(os.path.join(OUT, "bam_qc.tsv"), sep="\t", index=False)

    for mod in ["gex", "atac"]:
        sub = qc[(qc["modality"] == mod) & qc["exists"]]
        n_donors = len(sub)
        total = sub["n_reads"].sum()
        median = sub["n_reads"].median() if n_donors > 0 else 0
        print(f"{mod.upper()}: {n_donors} donors, {total:,.0f} total reads, "
              f"{median:,.0f} median reads/donor")

    # Flag donors missing a modality
    for d in donors:
        for mod in ["gex", "atac"]:
            row = qc[(qc["donor"] == d) & (qc["modality"] == mod)]
            if len(row) == 0 or not row.iloc[0]["exists"]:
                print(f"  NOTE: {d} missing {mod.upper()} BAM")

    print_done("030: BAM QC", OUT)


if __name__ == "__main__":
    main()

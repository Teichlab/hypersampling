#!/usr/bin/env python3
"""
01_extract_transgenes.py

Reads the SnapGene .dna plasmid files and extracts the transcribed transgene
cassette as a FASTA contig + GTF annotation for CellRanger custom reference.

Architecture (OE construct, RUNX126363-mCherry.dna, 9150 bp circular):
CMV enhancer/promoter -> RUNX1c CDS (1442 bp) -> FLAG -> IRES -> mCherry (711 bp) -> WPRE -> polyA

The plasmid is circular and the transcribed cassette wraps around position 0:
plasmid[7071:9150] + plasmid[0:2100]  ->  4179 bp linear contig

Only ONE contig is needed because the IRES+mCherry+WPRE region is 100% identical
between the OE and empty vector constructs - no multi-mapping risk.

Outputs (written to same directory as this script):
transgene.fa   - single contig: RUNX1_OE_transgene (4179 bp)
transgene.gtf  - two genes: RUNX1-transgene (638-2079), mCherry (2725-4080)

Usage:
python3 01_extract_transgenes.py

Requires: snapgene_reader (pip install snapgene_reader)
"""

import os
import sys
from pathlib import Path

try:
    from snapgene_reader import snapgene_file_to_dict
except ImportError:
    print("ERROR: snapgene_reader not installed. Run: pip install snapgene_reader")
    sys.exit(1)

# -- Paths --------------------------------------------------------------------

SCRIPT_DIR = Path(os.path.abspath(__file__)).parent
SEQ_DIR = SCRIPT_DIR / "sequences"
OE_FILE = SEQ_DIR / "RUNX126363-mCherry.dna"
EMP_FILE = SEQ_DIR / "mCherry.dna"
OUT_FA = SCRIPT_DIR / "transgene.fa"
OUT_GTF = SCRIPT_DIR / "transgene.gtf"

# -- Construct coordinates (0-based in plasmid) -------------------------------

# These are derived from the SnapGene feature annotations and verified against
# the RTF reference sequences provided by the collaborator.

CMV_START = 7071       # CMV enhancer start (OE plasmid)
WRAP_POINT = 9150      # plasmid length = wrap point for circular extraction
CASSETTE_END = 2100    # extend past WPRE into 3'LTR region

# Feature positions in the OE plasmid (0-based)
RUNX1_PLASMID_START = 7708
MCHERRY_PLASMID_START = 645
MCHERRY_PLASMID_END = 1356
WPRE_PLASMID_END = 2000
IRES_PLASMID_START = 70
IRES_PLASMID_END = 646


def extract_cassette(seq, cmv_start, wrap_point, cassette_end):
    """Extract the transcribed cassette from a circular plasmid sequence."""
    return seq[cmv_start:] + seq[:cassette_end]


def plasmid_to_contig(plasmid_pos, cmv_start, wrap_point):
    """Convert 0-based plasmid coordinate to 1-based contig coordinate."""
    if plasmid_pos >= cmv_start:
        return plasmid_pos - cmv_start + 1
    else:
        return (wrap_point - cmv_start) + plasmid_pos + 1


def write_fasta(filepath, name, sequence, line_width=80):
    """Write a single-entry FASTA file."""
    with open(filepath, "w") as f:
        f.write(f">{name}\n")
        for i in range(0, len(sequence), line_width):
            f.write(sequence[i:i + line_width] + "\n")


def write_gtf(filepath, contig_name, genes):
    """
    Write a GTF file with gene/transcript/exon entries.
    genes: list of (gene_id, gene_name, start, end) tuples (1-based coords)
    """
    with open(filepath, "w") as f:
        for gene_id, gene_name, start, end in genes:
            tx_id = f"{gene_id}-tx"
            attrs_gene = f'gene_id "{gene_id}"; gene_name "{gene_name}";'
            attrs_tx = f'gene_id "{gene_id}"; transcript_id "{tx_id}"; gene_name "{gene_name}";'
            for feature in ["gene", "transcript", "exon"]:
                attrs = attrs_gene if feature == "gene" else attrs_tx
                f.write(f"{contig_name}\tcustom\t{feature}\t{start}\t{end}\t.\t+\t.\t{attrs}\n")


def main():
    # -- Check input files exist ----------------------------------------
    for f in [OE_FILE, EMP_FILE]:
        if not f.exists():
            print(f"ERROR: {f} not found")
            print("Expected directory structure:")
            print("  custom_genome/")
            print("  ├── sequences/")
            print("  │   ├── RUNX126363-mCherry.dna")
            print("  │   └── mCherry.dna")
            print("  └── 01_extract_transgenes.py")
            sys.exit(1)

    # -- Read plasmid sequences -----------------------------------------
    print("Reading SnapGene files...")
    d_oe = snapgene_file_to_dict(str(OE_FILE))
    d_emp = snapgene_file_to_dict(str(EMP_FILE))
    seq_oe = d_oe["seq"]
    seq_emp = d_emp["seq"]
    print(f"  OE plasmid:  {len(seq_oe)} bp")
    print(f"  EMP plasmid: {len(seq_emp)} bp")

    assert len(seq_oe) == WRAP_POINT, \
        f"OE plasmid length {len(seq_oe)} != expected {WRAP_POINT}"

    # -- Extract transcribed cassette -----------------------------------
    cassette = extract_cassette(seq_oe, CMV_START, WRAP_POINT, CASSETTE_END)
    print(f"\nTranscribed cassette: {len(cassette)} bp")

    # -- Compute contig coordinates (1-based) ---------------------------
    runx1_start = plasmid_to_contig(RUNX1_PLASMID_START, CMV_START, WRAP_POINT)
    runx1_end = runx1_start + 1442 - 1  # 1442 bp CDS -> 638-2079

    mcherry_start = plasmid_to_contig(MCHERRY_PLASMID_START, CMV_START, WRAP_POINT)
    # Extend mCherry annotation through WPRE for 3' read capture
    mcherry_end = plasmid_to_contig(WPRE_PLASMID_END, CMV_START, WRAP_POINT)

    ires_start = plasmid_to_contig(IRES_PLASMID_START, CMV_START, WRAP_POINT)
    ires_end = plasmid_to_contig(IRES_PLASMID_END, CMV_START, WRAP_POINT)

    print("\nContig feature map (1-based):")
    print(f"  CMV enhancer+promoter:  1-{runx1_start - 1}")
    print(f"  RUNX1-transgene:        {runx1_start}-{runx1_end}  ({runx1_end - runx1_start + 1} bp)")
    print(f"  IRES (unannotated):     {ires_start}-{ires_end}")
    print(f"  mCherry (+WPRE):        {mcherry_start}-{mcherry_end}  ({mcherry_end - mcherry_start + 1} bp)")

    # -- Validate sequences ---------------------------------------------
    print("\nValidating...")

    # RUNX1 CDS should start with ATG
    runx1_seq = cassette[runx1_start - 1:runx1_end]
    assert runx1_seq[:3].upper() == "ATG", \
        f"RUNX1 CDS does not start with ATG: {runx1_seq[:10]}"
    print(f"  RUNX1 CDS starts with ATG: OK ({len(runx1_seq)} bp)")

    # mCherry CDS should start with ATG and end with stop codon
    # SnapGene uses 0-based half-open coords, so end is exclusive -> subtract 1 for inclusive
    mcherry_cds_end = plasmid_to_contig(MCHERRY_PLASMID_END, CMV_START, WRAP_POINT) - 1
    mcherry_seq = cassette[mcherry_start - 1:mcherry_cds_end]
    assert mcherry_seq[:3].upper() == "ATG", \
        f"mCherry CDS does not start with ATG: {mcherry_seq[:10]}"
    assert mcherry_seq[-3:].upper() == "TAA", \
        f"mCherry CDS does not end with stop codon: {mcherry_seq[-10:]}"
    print(f"  mCherry CDS starts ATG, ends TAA: OK ({len(mcherry_seq)} bp)")

    # Verify mCherry+WPRE identity between OE and EMP constructs
    # Use the mCherry CDS start through WPRE end
    oe_shared = seq_oe[MCHERRY_PLASMID_START:WPRE_PLASMID_END]

    # Find mCherry CDS in EMP construct
    emp_mcherry_start = None
    emp_wpre_end = None
    for feat in d_emp.get("features", []):
        if feat.get("name") == "mCherry" and feat.get("type") == "CDS":
            emp_mcherry_start = feat["start"]
        if feat.get("name") == "WPRE":
            emp_wpre_end = feat["end"]

    if emp_mcherry_start is not None and emp_wpre_end is not None:
        emp_shared = seq_emp[emp_mcherry_start:emp_wpre_end]
        if oe_shared.lower() == emp_shared.lower():
            print(f"  mCherry+WPRE identity (OE vs EMP): 100% match ({len(oe_shared)} bp)")
        else:
            print("  WARNING: mCherry+WPRE regions differ between constructs!")
    else:
        print("  WARNING: Could not verify mCherry/WPRE identity with EMP construct")

    # -- Write outputs --------------------------------------------------
    contig_name = "RUNX1_OE_transgene"

    write_fasta(OUT_FA, contig_name, cassette)
    print(f"\nWrote {OUT_FA}")

    genes = [
        ("RUNX1-transgene", "RUNX1-transgene", runx1_start, runx1_end),
        ("mCherry", "mCherry", mcherry_start, mcherry_end),
    ]
    write_gtf(OUT_GTF, contig_name, genes)
    print(f"Wrote {OUT_GTF}")

    # Print GTF for verification
    print(f"\n--- {OUT_GTF.name} ---")
    with open(OUT_GTF) as f:
        print(f.read())

    print("Done. Next step: run 02_mkref.sh")


if __name__ == "__main__":
    main()
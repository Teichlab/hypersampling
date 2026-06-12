import snapatac2_scooby as sp
import numpy as np
import sys

#we can now construct the fragment file
sp.pp.make_fragment_file(
    "gex_possorted_bam.bam", 
    output_file="gex.fragments.bed.gz",
    barcode_tag="CB", 
    umi_tag="UB",
    umi_regex=None, 
    stranded=True, 
    is_paired=False, 
    shift_left=0, 
    shift_right=0,
    xf_filter=True
)

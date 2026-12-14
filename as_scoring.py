#!/usr/bin/env python3
"""
Allele-specific modification of the gABC score using output of STARE and Allelome.PRO2 for RNA-seq and H3K27ac ChIP-seq

Example:
    python as_scoring.py \
        --stare alleleunspecific_ABCpp_scoredInteractions_c7.txt \
        --genes-ar rna_table.txt \
        --peaks-ar peak_table.txt \
        --approach a2_mp \
        --output results/approach2_mp \
        --gabc-cutoff 0.02 --maternal-cutoff 0.7 --paternal-cutoff 0.3
"""

import argparse
import os
import sys

from merge_filter_files import readingFiles, mergingARinfo, filterStareInteractions
from approach1_maternal_paternal_version import a1_mp_version
from approach1_absolute_version import a1_a_version
from approach2_maternal_paternal_version import a2_mp_version
from approach2_absolute_version import a2_a_version


# Reading name on the command line to choose the function for allele-specific modification
APPROACHES = {
    "a1_mp":  lambda df, args: a1_mp_version(df),
    "a1_abs": lambda df, args: a1_a_version(df),
    "a2_mp":  lambda df, args: a2_mp_version(df, args.maternal_cutoff, args.paternal_cutoff),
    "a2_abs": lambda df, args: a2_a_version(df, args.maternal_cutoff, args.paternal_cutoff),
}


def parse_args():
    '''
     Reading and checking the flags given on the command line.
    :return: argparse.Namespace with the attributes stare, genes_ar, peaks_ar, approach, output,
                 gabc_cutoff, maternal_cutoff, paternal_cutoff
     '''
    parser = argparse.ArgumentParser(
        description="Allele-specific gABC scores from STARE and Allelome.PRO2 output.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument("-s", "--stare", required=True,
                        help="STARE scored interactions file")
    parser.add_argument("-i", "--geneinfo", required=True,
                        help="STARE GeneInfo file")
    parser.add_argument("-g", "--genes-ar", required=True,
                        help="Allelome.PRO2 locus_table.txt of the genes (RNA-seq)")
    parser.add_argument("-p", "--peaks-ar", required=True,
                        help="Allelome.PRO2 locus_table.txt of the peaks (H3K27ac ChIP-seq)")
    parser.add_argument("-a", "--approach", required=True, choices=APPROACHES.keys(),
                        help="a1_mp = approach 1 maternal/paternal version, a1_abs = approach 1 absoluteversion, "
                             "a2_mp = approach 2 maternal/paternal version, a2_abs = approach 2 absolute version")
    parser.add_argument("-o", "--output", required=True,
                        help="Output file name without extension, saved as tab-separated .txt")
    parser.add_argument("--gabc-cutoff", type=float, default=0.02,
                        help="Min gABC-Score of a gene-enhancer interaction")
    parser.add_argument("--maternal-cutoff", type=float, default=0.7,
                        help="Enhancer classified as maternal if AR_peak >= Cut off")
    parser.add_argument("--paternal-cutoff", type=float, default=0.3,
                        help="Enhancer  be classified as paternal if AR_peak <= Cut off")

    args = parser.parse_args()

    # Checking the input
    for path in (args.stare, args.genes_ar, args.peaks_ar, args.geneinfo):
        if not os.path.isfile(path):
            parser.error(f"File not found: {path}")
    if not 0 <= args.paternal_cutoff < args.maternal_cutoff <= 1:
        parser.error("Cut-offs must satisfy 0 <= paternal-cutoff < maternal-cutoff <= 1")
    if args.gabc_cutoff < 0:
        parser.error("gABC-cutoff must be >= 0")

    return args


def main():
    args = parse_args()

    stare, geneinfo, genes_ar, peaks_ar = readingFiles(args.stare, args.geneinfo, args.genes_ar, args.peaks_ar)
    stare = mergingARinfo(stare, genes_ar, peaks_ar, geneinfo)
    stare = filterStareInteractions(stare, args.gabc_cutoff)

    if stare.empty:
        sys.exit("No interactions in STARE file.")

    result = APPROACHES[args.approach](stare, args)

    args.output += ".txt"

    out_dir = os.path.dirname(args.output)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    result.to_csv(args.output, sep="\t", index=False)

if __name__ == "__main__":
    main()
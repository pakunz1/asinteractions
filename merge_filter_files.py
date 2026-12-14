#!/usr/bin/env python3
"""
Reads the STARE output and the Allelome.PRO2 outputs for RNA-seq and H3K27ac ChIP-seq,
adds the AR of the genes and the AR of the peaks to the STARE file and applies a gABC cut-off
for the interactions and filters by genes having an AR value.

STARE and Allelome.PRO2 have to be run on the same RNA-seq and H3K27ac ChIP-seq data
with the same reference genome.

These functions are imported by as_scoring.py and are shared by all four approaches.
"""
import numpy as np
import pandas as pd

def readingFiles(stare_path,geneinfo_path, genes_ar_path, peaks_ar_path):
    """
    Reading the tab-separated input files as pandas dataframes.
    :param stare_path: path to the STARE scored_interactions file
    :param geneinfo_path: path to the STARE GeneInfo file
    :param genes_ar_path: path to the Allelome.PRO2 locus_table of the genes (RNA-seq)
    :param peaks_ar_path: path to the Allelome.PRO2 locus_table of the peaks (H3K27ac ChIP-seq)
    :return: the files as pandas dataframes
    """
    # reading STARE result files
    stare = pd.read_csv(stare_path, sep="\t", low_memory=False)
    geneinfo = pd.read_csv(geneinfo_path, sep="\t", low_memory=False)
    # reading Allelome.PRO2 result file for gene AR values
    genes_ar = pd.read_csv(genes_ar_path, sep="\t")
    # reading Allelome.PRO2 result file for peak AR values
    peaks_ar = pd.read_csv(peaks_ar_path, sep="\t")
    return stare,geneinfo, genes_ar, peaks_ar


def mergingARinfo(stare, genes_ar, peaks_ar, geneinfo):
    """
    Adding the AR of the gene and the AR + name of the peak and
    adding the number of enhancers per gene from the STARE GeneInfo file to the STARE file.
    :param stare: STARE dataframe
    :param genes_ar: Allelome.PRO2 dataframe of the genes
    :param peaks_ar: Allelome.PRO2 dataframe of the peaks
    :return: STARE dataframe with the additional columns "gene_id", "AR_gene", "peak_name", "AR_peak"
    """
    stare = stare.copy()
    peaks_ar = peaks_ar.copy()

   # Adding the total enhancer counts from geneinfo file
    enhancer_counts = geneinfo[["Ensembl ID", "#ENHANCER"]].rename(
        columns={"#ENHANCER": "nEnhancer_STARE"})
    enhancer_counts = enhancer_counts.drop_duplicates("Ensembl ID")

    stare = stare.merge(enhancer_counts, on="Ensembl ID", how="left")

    # Adding the AR of the gene by using the "Ensembl ID" without version number
    stare["gene_id"] = stare["Ensembl ID"].str.replace(r"\..*$", "", regex=True)

    gene_ar = genes_ar[["name", "allelic_ratio"]].rename(
        columns={"name": "gene_id", "allelic_ratio": "AR_gene"})
    gene_ar = gene_ar.drop_duplicates("gene_id")

    stare = stare.merge(gene_ar, on="gene_id", how="left")

    # Adding the AR and the name of the peak by using chr:start-end as "PeakID"
    peaks_ar["PeakID"] = (peaks_ar["chr"].astype(str).str.replace("chr", "", regex=False) + ":" +
                          peaks_ar["start"].astype(str) + "-" +
                          peaks_ar["end"].astype(str))

    peak_ar = peaks_ar[["PeakID", "name", "allelic_ratio"]].rename(
        columns={"name": "peak_name", "allelic_ratio": "AR_peak"})
    peak_ar = peak_ar.drop_duplicates("PeakID")

    stare = stare.merge(peak_ar, on="PeakID", how="left")

    return stare



def filterStareInteractions(stare, gabc_cutoff=0.02):
    """
    Keeping only interactions with ABC-Score >= gabc_cutoff and genes having an AR value.
    :param stare: STARE dataframe with AR information
    :param gabc_cutoff: minimal gABC score of an interaction (default 0.02)
    :return: filtered STARE dataframe
    """
    filtered = stare[(stare["ABC-Score"] >= gabc_cutoff) & stare["AR_gene"].notna()]
    return filtered.copy()

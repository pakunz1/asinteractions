#!/usr/bin/env python3
"""Approach 2, absolute version (a2_abs)."""
import numpy as np
import pandas as pd


def a2_a_version(stare_file):
    """
        For every gene the allele-specific enhancers (AR >= maternal_cutoff or AR <= paternal_cutoff) are counted
        and their scaled ABC-Scores are summed up. The counts get multiplied with the gABC Score of the corresponding
        allele specific enhancers.
        :param stare_file: pandas dataframe with required columns: "Ensembl ID", "PeakID", "ABC-Score", "AR_peak"
        :param maternal_cutoff: AR_peak >= this value -> allele-specific (maternal) enhancer
        :param paternal_cutoff: AR_peak <= this value -> allele-specific (paternal) enhancer
        :return: modified stare_file with additional columns: "nEnhancer", "nEnhancer_a", "gene_sum(ABC)",
                 "ABC_scaled", "sum(gABC)a", "as_value"
        """

    # Grouping per Gene
    gene = stare_file.groupby("Ensembl ID")

    # Calculating the general enhancer counts for 1 gene
    stare_file["nEnhancer"] = gene["PeakID"].transform("size")

    # Counting the peaks wich are allele-specific for one gene
    is_as = (stare_file["AR_peak"] >= 0.7) | (stare_file["AR_peak"] <= 0.3)
    stare_file["nEnhancer_a"] = is_as.groupby(stare_file["Ensembl ID"]).transform("sum")

    # Calculating the sum of ABC Score which is covered by the enhancers having ABC >= 0.02
    stare_file["gene_sum(ABC)"] = gene["ABC-Score"].transform("sum")

    # Calculating the new scaled ABC-Score for every enhancer-gene interaction
    stare_file["ABC_scaled"] = stare_file["ABC-Score"] /stare_file["gene_sum(ABC)"]

    # Calculating the sum of ABC-Scores for every enhancer classified as allelespecific per gene
    stare_file["sum(gABC)a"] = stare_file["ABC_scaled"].where(is_as, 0).groupby(
        stare_file["Ensembl ID"]).transform("sum")

    # Weighting the ratios of maternal and paternal enhancers for 1 gene by using the summed up ABC Scores
    stare_file["as_value"] = stare_file["sum(gABC)a"] * stare_file["nEnhancer_a"]

    return stare_file


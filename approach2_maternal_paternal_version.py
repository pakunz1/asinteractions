#!/usr/bin/env python3
"""Approach 2, maternal/paternal version (a2_mp)."""
import numpy as np
import pandas as pd


def a2_mp_version(stare_file, maternal_cutoff=0.7, paternal_cutoff=0.3):
    """
    For every gene the counts of maternal (AR >= maternal_cutoff) and paternal (AR <= paternal_cutoff) enhancers are made.
    These counts are  multiplied with the summed scaled ABC-Scores of the maternal/paternal enhancers.
    The gene is then classified as maternal (+1), paternal (-1) or biallelic (0), depending on whether
    the maternal value is higher, lower or equal to the paternal value. Also the distance of the maternal
    and paternal value is calculated.
    :param stare_file: pandas dataframe with required columns: "Ensembl ID", "PeakID", "ABC-Score", "AR_peak"
    :param maternal_cutoff: AR_peak >= this value -> maternal enhancer
    :param paternal_cutoff: AR_peak <= this value -> paternal enhancer
    :return: modified stare_file with additional columns: "nEnhancer", "nEnhancer_m", "nEnhancer_p",
             "gene_sum(ABC)", "ABC_scaled", "sum(gABC)m", "sum(gABC)p", "maternal_value", "paternal_value",
             "dist_m_p", "prediction_value"
    """
    # Grouping per Gene
    gene = stare_file.groupby("Ensembl ID")

    # Calculating the general enhancer counts for 1 gene
    stare_file["nEnhancer"] = gene["PeakID"].transform("size")

    # Calculating the maternal enhancer counts for 1 gene
    is_maternal = stare_file["AR_peak"] >= 0.7
    stare_file["nEnhancer_m"] = is_maternal.groupby(stare_file["Ensembl ID"]).transform("sum")

    # Calculating the paternal enhancer counts for 1 gene
    is_paternal = stare_file["AR_peak"] <= 0.3
    stare_file["nEnhancer_p"] = is_paternal.groupby(stare_file["Ensembl ID"]).transform("sum")

    # Calculating the sum of ABC Score which is covered by the enhancers having ABC >= 0.02
    stare_file["gene_sum(ABC)"] = gene["ABC-Score"].transform("sum")

    # calculating up scaled ABC-Score for every enhancer
    stare_file["ABC_scaled"] = stare_file["ABC-Score"] / stare_file["gene_sum(ABC)"]

    # Calculating the sum of ABC-Scores for every enhancer classified as maternal or paternal per gene
    stare_file["sum(gABC)m"] = stare_file["ABC_scaled"].where(is_maternal, 0).groupby(
        stare_file["Ensembl ID"]).transform("sum")
    stare_file["sum(gABC)p"] = stare_file["ABC_scaled"].where(is_paternal, 0).groupby(
        stare_file["Ensembl ID"]).transform("sum")

    # Weighting the counts for maternal and paternal enhancers for 1 gene by using the scaled summed up ABC Scores
    stare_file["maternal_value"] = stare_file["sum(gABC)m"] * stare_file["nEnhancer_m"]
    stare_file["paternal_value"] = stare_file["sum(gABC)p"] * stare_file["nEnhancer_p"]

    # Calculating the deviation between maternal and paternal value
    stare_file["dist_m_p"] = stare_file["maternal_value"] - stare_file["paternal_value"]

    # classification by valued +1, 0 and -1
    # +1 if maternal_value > paternal_value, -1 if maternal_value < paternal_value, 0 else
    stare_file["prediction_value"] = np.sign(stare_file["dist_m_p"].round(10)).astype(int)

    return stare_file




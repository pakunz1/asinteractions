#!/usr/bin/env python3
"""Approach 1, absolute version (a1_abs)."""
import pandas as pd


def a1_a_version(stare_file):
    """
    The ABC-Score is scaled per gene (ABC / sum of ABC of the gene). This scaled score is multiplied with
    the AR of the peak for gmABC and with (1-AR) for gpABC.
    |delta| is the absolute deviation of gmABC and gpABC and sum(|delta|)_perGene is the sum of |delta|
    per gene over all enhancers.
    :param stare_file: pandas dataframe with required columns: "Ensembl ID", "ABC-Score", "AR_peak"
    :return: modified stare_file with additional columns: "gene_sum(ABC)", "ABC_scaled", "gmABC", "gpABC",
             "|delta|", "sum(|delta|)_perGene"
    """
    # Grouping per Gene
    gene = stare_file.groupby("Ensembl ID")

    # Calculating the sum of ABC Score which is covered by the enhancers having ABC >= 0.02 for one gene
    stare_file["gene_sum(ABC)"] = gene["ABC-Score"].transform("sum")

    # Calculating the new scaled ABC-Score for every enhancer-gene interaction
    stare_file["ABC_scaled"] = stare_file["ABC-Score"] / stare_file["gene_sum(ABC)"]

    # Calculating the maternal gABC by using ABC-Score*AR_peak
    stare_file["gmABC"] = stare_file["ABC-scaled"] * stare_file["AR_peak"]

    # Calculating the paternal gABC by using ABC-Score*(1-AR_peak)
    stare_file["gpABC"] = stare_file["ABC-scaled"] * (1-stare_file["AR_peak"])


    # Calculating the absolute deviation
    stare_file["|delta|"] = (stare_file["gmABC"] - stare_file["gpABC"]).abs()

    # Calculating the "sum(|delta|)_perGene"
    stare_file["sum(|delta|)_perGene"] = stare_file.groupby("Ensembl ID")["|delta|"].transform("sum")

    return stare_file

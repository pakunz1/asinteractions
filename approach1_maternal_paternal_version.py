#!/usr/bin/env python3
"""Approach 1, maternal/paternal version (a1_mp)."""
import pandas as pd


def a1_mp_version(stare_file):
    """
    To modify the gABC score the "ABC-Score" in stare_file is multiplied with the AR of the peak for gmABC
    and multiplied with (1-AR) for gpABC. Then the deviation of the gmABC and gpABC is calculated.
    The AR is used continuously, so the maternal/paternal cut-offs are not used here.
    :param stare_file: pandas dataframe with required columns: "ABC-Score", "AR_peak"
    :return: modified stare_file with additional columns: "gmABC", "gpABC", "delta"
    """
    # Calculating the maternal gABC by using ABC-Score*AR_peak
    stare_file["gmABC"] = stare_file["ABC-Score"] * stare_file["AR_peak"]

    # Calculating the paternal gABC by using ABC-Score*(1-AR_peak)
    stare_file["gpABC"] = stare_file["ABC-Score"] * (1 - stare_file["AR_peak"])

    # Calculating the deviation of gmABC and gpABC (= ABC-Score * (2*AR_peak - 1))
    stare_file["delta"] = stare_file["gmABC"] - stare_file["gpABC"]

    return stare_file

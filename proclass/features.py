"""Sequence cleaning and sequence-derived numeric features."""

from collections import Counter

import numpy as np
import pandas as pd

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
HYDROPHOBIC = set("AVILMFWY")
POSITIVE = set("KRH")
NEGATIVE = set("DE")
POLAR = set("STNQ")


def clean_sequence(sequence: str) -> str:
    """Return uppercase sequence containing only standard amino acids."""
    sequence = str(sequence).upper().replace(" ", "").replace("\n", "")
    return "".join(aa for aa in sequence if aa in AMINO_ACIDS)


def sequence_features(sequence: str) -> dict:
    """Calculate numeric, sequence-derived features for one protein."""
    sequence = clean_sequence(sequence)

    if len(sequence) == 0:
        raise ValueError("Sequence is empty after cleaning.")

    length = len(sequence)
    counts = Counter(sequence)

    features = {
        "sequence_length": length,
        "hydrophobic_fraction": sum(counts[aa] for aa in HYDROPHOBIC) / length,
        "positive_fraction": sum(counts[aa] for aa in POSITIVE) / length,
        "negative_fraction": sum(counts[aa] for aa in NEGATIVE) / length,
        "polar_fraction": sum(counts[aa] for aa in POLAR) / length,
        "charge_proxy": (
            sum(counts[aa] for aa in POSITIVE)
            - sum(counts[aa] for aa in NEGATIVE)
        ) / length,
    }

    for aa in AMINO_ACIDS:
        features[f"freq_{aa}"] = counts[aa] / length

    frequencies = np.array(
        [counts[aa] / length for aa in AMINO_ACIDS if counts[aa] > 0]
    )
    features["aa_composition_entropy"] = -np.sum(
        frequencies * np.log2(frequencies)
    )

    return features


def build_feature_table(data: pd.DataFrame) -> pd.DataFrame:
    """Transform all sequences into one numerical feature matrix."""
    features = [sequence_features(seq) for seq in data["sequence"]]
    return pd.DataFrame(features, index=data.index)

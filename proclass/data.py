"""Loading and cleaning of UniProt TSV downloads."""

from pathlib import Path

import pandas as pd

from .features import clean_sequence

DEFAULT_STRIP_PREFIX = "human_"


def label_from_filename(file, strip_prefix: str = DEFAULT_STRIP_PREFIX) -> str:
    """Return the class label for a data file (file name without extension).

    If ``strip_prefix`` is given, it is removed from the name, so
    ``human_GPCR.txt`` becomes ``GPCR``.
    """
    stem = Path(file).stem
    return stem.replace(strip_prefix, "") if strip_prefix else stem


def load_data(
    data_dir: str,
    strip_prefix: str = DEFAULT_STRIP_PREFIX,
    verbose: bool = True,
) -> pd.DataFrame:
    """Read every .txt file in data_dir; the class is taken from the file name.

    Proteins that appear in more than one class are removed.
    """
    files = sorted(Path(data_dir).glob("*.txt"))
    if not files:
        raise FileNotFoundError(f"No .txt files found in '{data_dir}'.")

    frames = []
    for file in files:
        df = pd.read_csv(file, sep="\t")
        label = label_from_filename(file, strip_prefix)
        df = df[["Entry", "Sequence"]].rename(
            columns={"Entry": "id", "Sequence": "sequence"}
        )
        df["class"] = label
        frames.append(df)
        if verbose:
            print(f"Loaded {len(df)} proteins from {file.name} -> class '{label}'")

    data = pd.concat(frames, ignore_index=True)

    ambiguous = data[data.duplicated("id", keep=False)]["id"].unique()
    if len(ambiguous) > 0:
        if verbose:
            print(f"Removed {len(ambiguous)} proteins found in more than one class.")
        data = data[~data["id"].isin(ambiguous)]

    return data.reset_index(drop=True)


def clean_dataset(data: pd.DataFrame):
    """Clean sequences, drop empty ones and remove duplicate sequences.

    Returns the cleaned table and the number of proteins before filtering.
    """
    data = data.copy()
    data["sequence"] = data["sequence"].map(clean_sequence)
    data["class"] = data["class"].astype(str)

    before_filter = len(data)
    data = data[data["sequence"].str.len() > 0].copy()
    data = data.drop_duplicates(subset="sequence").reset_index(drop=True)

    return data, before_filter

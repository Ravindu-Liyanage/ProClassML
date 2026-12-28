import argparse
from collections import Counter
from pathlib import Path
import math

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix,
)
from sklearn.model_selection import train_test_split
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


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

def load_data(data_dir: str) -> pd.DataFrame:
    """Read every .txt file in data_dir; the class is taken from the file name."""
    files = sorted(Path(data_dir).glob("*.txt"))
    if not files:
        raise FileNotFoundError(f"No .txt files found in '{data_dir}'.")

    frames = []
    for file in files:
        df = pd.read_csv(file, sep="\t")
        label = file.stem.replace("human_", "")
        df = df[["Entry", "Sequence"]].rename(
            columns={"Entry": "id", "Sequence": "sequence"}
        )
        df["class"] = label
        frames.append(df)
        print(f"Loaded {len(df)} proteins from {file.name} -> class '{label}'")

    data = pd.concat(frames, ignore_index=True)

    # Remove proteins that appear in more than one class
    ambiguous = data[data.duplicated("id", keep=False)]["id"].unique()
    if len(ambiguous) > 0:
        print(f"Removed {len(ambiguous)} proteins found in more than one class.")
        data = data[~data["id"].isin(ambiguous)]

    return data.reset_index(drop=True)

def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Classify protein functional classes from sequence features."
    )

    parser.add_argument(
        "--data-dir",
        default="Data",
        help="Folder containing one .txt file per class (UniProt TSV downloads)",
    )

    parser.add_argument(
        "--model",
        choices=["knn", "random_forest"],
        default="knn",
        help="Machine-learning classifier",
    )

    parser.add_argument(
        "--train-size",
        type=float,
        default=0.80,
        help="Fraction of proteins used for training, e.g. 0.80",
    )

    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reproducible splitting",
    )

    parser.add_argument(
        "--k",
        type=int,
        default=7,
        help="Number of neighbours for KNN",
    )

    parser.add_argument(
        "--n-trees",
        type=int,
        default=300,
        help="Number of trees for random forest",
    )

    return parser.parse_args()


def main():
    args = parse_arguments()

    if not 0 < args.train_size < 1:
        raise ValueError("--train-size must be greater than 0 and less than 1.")

    Path("results").mkdir(exist_ok=True)

    data = load_data(args.data_dir)
    data["sequence"] = data["sequence"].map(clean_sequence)
    data["class"] = data["class"].astype(str)

    before_filter = len(data)
    data = data[data["sequence"].str.len() > 0].copy()
    data = data.drop_duplicates(subset="sequence").reset_index(drop=True)

    print(f"Proteins before cleaning: {before_filter}")
    print(f"Proteins after cleaning and deduplication: {len(data)}")
    print("\nProteins per class:")
    print(data["class"].value_counts())

    if data["class"].value_counts().min() < 2:
        raise ValueError(
            "Every class must contain at least two proteins for a stratified split."
        )

    X = build_feature_table(data)
    y = data["class"]

    X_train, X_test, y_train, y_test, train_ids, test_ids = train_test_split(
        X,
        y,
        data["id"],
        train_size=args.train_size,
        random_state=args.seed,
        stratify=y,
    )

    if args.model == "knn":
        model = Pipeline(
            steps=[
                ("scaler", StandardScaler()),
                ("classifier", KNeighborsClassifier(n_neighbors=args.k)),
            ]
        )
    else:
        model = RandomForestClassifier(
            n_estimators=args.n_trees,
            random_state=args.seed,
            class_weight="balanced",
            n_jobs=-1,
        )

    model.fit(X_train, y_train)
    predictions = model.predict(X_test)

    accuracy = accuracy_score(y_test, predictions)

    print(f"\nModel: {args.model}")
    print(f"Training proteins: {len(X_train)}")
    print(f"Testing proteins: {len(X_test)}")
    print(f"Accuracy: {accuracy:.3f}\n")
    print("Classification report:")
    print(classification_report(y_test, predictions, zero_division=0))

    prediction_table = pd.DataFrame(
        {
            "id": test_ids.values,
            "actual_class": y_test.values,
            "predicted_class": predictions,
            "correct": y_test.values == predictions,
        }
    )

    prediction_table.to_csv("results/predictions.csv", index=False)

    labels = sorted(y.unique())
    cm = confusion_matrix(y_test, predictions, labels=labels)

    cm_table = pd.DataFrame(
        cm,
        index=[f"Actual: {label}" for label in labels],
        columns=[f"Predicted: {label}" for label in labels],
    )

    print("Confusion matrix:")
    print(cm_table)

    plt.figure(figsize=(7, 6))
    sns.heatmap(
        cm_table,
        annot=True,
        fmt="d",
        cmap="Blues",
        cbar=False,
    )
    plt.title(f"Confusion matrix: {args.model}")
    plt.tight_layout()
    plt.savefig("results/confusion_matrix.png", dpi=200)
    plt.close()

    with open("results/metrics.txt", "w", encoding="utf-8") as output:
        output.write(f"Model: {args.model}\n")
        output.write(f"Train size: {args.train_size}\n")
        output.write(f"Random seed: {args.seed}\n")
        output.write(f"Training proteins: {len(X_train)}\n")
        output.write(f"Testing proteins: {len(X_test)}\n")
        output.write(f"Accuracy: {accuracy:.4f}\n\n")
        output.write(classification_report(y_test, predictions, zero_division=0))
        output.write("\n\nConfusion matrix:\n")
        output.write(cm_table.to_string())

    if args.model == "random_forest":
        feature_importance = pd.DataFrame(
            {
                "feature": X.columns,
                "importance": model.feature_importances_,
            }
        ).sort_values("importance", ascending=False)

        feature_importance.to_csv(
            "results/feature_importance.csv",
            index=False,
        )

        print("\nTop 10 random-forest features:")
        print(feature_importance.head(10).to_string(index=False))

    print("\nFiles written:")
    print("- results/predictions.csv")
    print("- results/confusion_matrix.png")
    print("- results/metrics.txt")


if __name__ == "__main__":
    main()

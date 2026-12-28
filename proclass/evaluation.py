"""Evaluation helpers: tables, plots and result files."""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from sklearn.metrics import confusion_matrix


def confusion_table(y_true, y_pred, labels) -> pd.DataFrame:
    """Confusion matrix as a labelled DataFrame (rows = actual)."""
    cm = confusion_matrix(y_true, y_pred, labels=labels)
    return pd.DataFrame(
        cm,
        index=[f"Actual: {label}" for label in labels],
        columns=[f"Predicted: {label}" for label in labels],
    )


def prediction_table(ids, y_true, y_pred) -> pd.DataFrame:
    """One row per test protein with actual and predicted class."""
    return pd.DataFrame(
        {
            "id": list(ids),
            "actual_class": list(y_true),
            "predicted_class": list(y_pred),
            "correct": [a == p for a, p in zip(y_true, y_pred)],
        }
    )


def plot_confusion_matrix(cm_table: pd.DataFrame, model_name: str, path) -> None:
    """Save the confusion matrix as a heat map."""
    plt.figure(figsize=(7, 6))
    sns.heatmap(cm_table, annot=True, fmt="d", cmap="Blues", cbar=False)
    plt.title(f"Confusion matrix: {model_name}")
    plt.tight_layout()
    plt.savefig(path, dpi=200)
    plt.close()


def write_metrics(
    path,
    model_name: str,
    train_size: float,
    seed: int,
    n_train: int,
    n_test: int,
    accuracy: float,
    report: str,
    cm_table: pd.DataFrame,
) -> None:
    """Write the summary of one run to a text file."""
    with open(path, "w", encoding="utf-8") as output:
        output.write(f"Model: {model_name}\n")
        output.write(f"Train size: {train_size}\n")
        output.write(f"Random seed: {seed}\n")
        output.write(f"Training proteins: {n_train}\n")
        output.write(f"Testing proteins: {n_test}\n")
        output.write(f"Accuracy: {accuracy:.4f}\n\n")
        output.write(report)
        output.write("\n\nConfusion matrix:\n")
        output.write(cm_table.to_string())


def feature_importance_table(feature_names, importances) -> pd.DataFrame:
    """Features ranked by importance (highest first)."""
    return pd.DataFrame(
        {"feature": list(feature_names), "importance": list(importances)}
    ).sort_values("importance", ascending=False)


def ensure_dir(path) -> Path:
    """Create the output folder if needed and return it as a Path."""
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    return path

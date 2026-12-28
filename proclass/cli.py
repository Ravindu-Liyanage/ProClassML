"""Command-line interface and the end-to-end pipeline."""

import argparse

from sklearn.metrics import accuracy_score, classification_report
from sklearn.model_selection import train_test_split

from .data import DEFAULT_STRIP_PREFIX, clean_dataset, load_data
from .evaluation import (
    confusion_table,
    ensure_dir,
    feature_importance_table,
    plot_confusion_matrix,
    prediction_table,
    write_metrics,
)
from .features import build_feature_table
from .models import MODEL_CHOICES, build_model


def parse_arguments(argv=None):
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
        choices=MODEL_CHOICES,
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
        "--k", type=int, default=7, help="Number of neighbours for KNN"
    )
    parser.add_argument(
        "--n-trees",
        type=int,
        default=300,
        help="Number of trees for random forest",
    )
    parser.add_argument(
        "--strip-prefix",
        default=DEFAULT_STRIP_PREFIX,
        help="Prefix removed from file names to form class labels "
        "(default: 'human_'; use '' to keep file names unchanged)",
    )
    parser.add_argument(
        "--output-dir",
        default="results",
        help="Folder where result files are written",
    )
    return parser.parse_args(argv)


def run(args) -> dict:
    """Run the full pipeline and return the main results."""
    if not 0 < args.train_size < 1:
        raise ValueError("--train-size must be greater than 0 and less than 1.")

    out_dir = ensure_dir(args.output_dir)

    data = load_data(args.data_dir, strip_prefix=args.strip_prefix)
    data, before_filter = clean_dataset(data)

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

    model = build_model(args.model, k=args.k, n_trees=args.n_trees, seed=args.seed)
    model.fit(X_train, y_train)
    predictions = model.predict(X_test)

    accuracy = accuracy_score(y_test, predictions)
    report = classification_report(y_test, predictions, zero_division=0)

    print(f"\nModel: {args.model}")
    print(f"Training proteins: {len(X_train)}")
    print(f"Testing proteins: {len(X_test)}")
    print(f"Accuracy: {accuracy:.3f}\n")
    print("Classification report:")
    print(report)

    prediction_table(test_ids.values, y_test.values, predictions).to_csv(
        out_dir / "predictions.csv", index=False
    )

    labels = sorted(y.unique())
    cm_table = confusion_table(y_test, predictions, labels)

    print("Confusion matrix:")
    print(cm_table)

    plot_confusion_matrix(cm_table, args.model, out_dir / "confusion_matrix.png")

    write_metrics(
        out_dir / "metrics.txt",
        args.model,
        args.train_size,
        args.seed,
        len(X_train),
        len(X_test),
        accuracy,
        report,
        cm_table,
    )

    if args.model == "random_forest":
        importance = feature_importance_table(X.columns, model.feature_importances_)
        importance.to_csv(out_dir / "feature_importance.csv", index=False)

        print("\nTop 10 random-forest features:")
        print(importance.head(10).to_string(index=False))

    print("\nFiles written:")
    print(f"- {out_dir / 'predictions.csv'}")
    print(f"- {out_dir / 'confusion_matrix.png'}")
    print(f"- {out_dir / 'metrics.txt'}")

    return {"accuracy": accuracy, "n_train": len(X_train), "n_test": len(X_test)}


def main(argv=None):
    return run(parse_arguments(argv))

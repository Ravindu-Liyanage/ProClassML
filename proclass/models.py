"""Construction of the supported classifiers."""

from sklearn.ensemble import RandomForestClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

MODEL_CHOICES = ("knn", "random_forest")


def build_model(name: str, k: int = 7, n_trees: int = 300, seed: int = 42):
    """Return an unfitted classifier.

    ``knn`` is a standardised K-nearest-neighbours pipeline;
    ``random_forest`` uses balanced class weights.
    """
    if name == "knn":
        return Pipeline(
            steps=[
                ("scaler", StandardScaler()),
                ("classifier", KNeighborsClassifier(n_neighbors=k)),
            ]
        )
    if name == "random_forest":
        return RandomForestClassifier(
            n_estimators=n_trees,
            random_state=seed,
            class_weight="balanced",
            n_jobs=-1,
        )
    raise ValueError(f"Unknown model '{name}'. Choose from {MODEL_CHOICES}.")

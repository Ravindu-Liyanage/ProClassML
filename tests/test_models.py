import pytest
from sklearn.ensemble import RandomForestClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import Pipeline

from proclass.models import build_model


def test_build_model_knn_is_scaled_pipeline_with_requested_k():
    model = build_model("knn", k=5)
    assert isinstance(model, Pipeline)
    assert isinstance(model.named_steps["classifier"], KNeighborsClassifier)
    assert model.named_steps["classifier"].n_neighbors == 5


def test_build_model_random_forest_settings():
    model = build_model("random_forest", n_trees=50, seed=7)
    assert isinstance(model, RandomForestClassifier)
    assert model.n_estimators == 50
    assert model.random_state == 7
    assert model.class_weight == "balanced"


def test_build_model_unknown_name_raises_error():
    with pytest.raises(ValueError):
        build_model("svm")

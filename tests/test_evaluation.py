from proclass.evaluation import (
    confusion_table,
    feature_importance_table,
    prediction_table,
    write_metrics,
)


def test_confusion_table_counts_and_labels():
    y_true = ["a", "a", "b", "b"]
    y_pred = ["a", "b", "b", "b"]
    table = confusion_table(y_true, y_pred, ["a", "b"])
    assert table.loc["Actual: a", "Predicted: a"] == 1
    assert table.loc["Actual: a", "Predicted: b"] == 1
    assert table.loc["Actual: b", "Predicted: b"] == 2


def test_prediction_table_marks_correct_predictions():
    table = prediction_table(["p1", "p2"], ["a", "b"], ["a", "a"])
    assert list(table["correct"]) == [True, False]


def test_feature_importance_table_is_sorted_descending():
    table = feature_importance_table(["f1", "f2", "f3"], [0.1, 0.7, 0.2])
    assert list(table["feature"]) == ["f2", "f3", "f1"]


def test_write_metrics_creates_summary_file(tmp_path):
    cm = confusion_table(["a", "b"], ["a", "b"], ["a", "b"])
    path = tmp_path / "metrics.txt"
    write_metrics(path, "knn", 0.8, 42, 8, 2, 1.0, "report", cm)
    text = path.read_text(encoding="utf-8")
    assert "Model: knn" in text
    assert "Accuracy: 1.0000" in text
    assert "Confusion matrix:" in text

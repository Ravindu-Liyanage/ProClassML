import random

import pytest

from proclass.cli import main, parse_arguments


def make_data(folder, n=20, seed=0):
    rng = random.Random(seed)
    bias = {"alpha": "AVILM", "beta": "DEKRH", "gamma": "STNQG"}
    for name, letters in bias.items():
        lines = ["Entry\tSequence"]
        for i in range(n):
            seq = "".join(rng.choice(letters + "ACDEFGHIKLMNPQRSTVWY") for _ in range(60))
            lines.append(f"{name}{i}\t{seq}")
        (folder / f"human_{name}.txt").write_text("\n".join(lines) + "\n")


def test_parse_arguments_defaults():
    args = parse_arguments([])
    assert (args.model, args.train_size, args.seed, args.k) == ("knn", 0.8, 42, 7)
    assert args.n_trees == 300 and args.strip_prefix == "human_"


@pytest.mark.parametrize("model", ["knn", "random_forest"])
def test_main_runs_end_to_end_and_writes_results(tmp_path, model):
    data_dir, out_dir = tmp_path / "Data", tmp_path / "out"
    data_dir.mkdir()
    make_data(data_dir)

    result = main(
        ["--data-dir", str(data_dir), "--model", model, "--output-dir", str(out_dir), "--n-trees", "20"]
    )

    assert 0.0 <= result["accuracy"] <= 1.0
    assert result["n_train"] + result["n_test"] == 60
    for name in ["predictions.csv", "confusion_matrix.png", "metrics.txt"]:
        assert (out_dir / name).exists()
    assert (out_dir / "feature_importance.csv").exists() == (model == "random_forest")


def test_main_rejects_invalid_train_size(tmp_path):
    with pytest.raises(ValueError):
        main(["--data-dir", str(tmp_path), "--train-size", "1.5"])

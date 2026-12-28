import pandas as pd
import pytest

from ProClassML import (
    build_feature_table,
    clean_sequence,
    load_data,
    sequence_features,
)


def test_clean_sequence_uppercases_and_removes_invalid_characters():
    assert clean_sequence("ac d\nXz*") == "ACD"


def test_sequence_features_known_values():
    f = sequence_features("AADE")  # 2 x A, 1 x D, 1 x E
    assert f["sequence_length"] == 4
    assert f["hydrophobic_fraction"] == pytest.approx(0.5)
    assert f["negative_fraction"] == pytest.approx(0.5)
    assert f["positive_fraction"] == pytest.approx(0.0)
    assert f["charge_proxy"] == pytest.approx(-0.5)
    assert f["freq_A"] == pytest.approx(0.5)
    assert f["aa_composition_entropy"] == pytest.approx(1.5)


def test_sequence_features_empty_sequence_raises_error():
    with pytest.raises(ValueError):
        sequence_features("123 !!")  # nothing valid left after cleaning


def test_build_feature_table_shape_and_index():
    data = pd.DataFrame({"sequence": ["AADE", "KKLLV", "GGGG"]}, index=[10, 11, 12])
    table = build_feature_table(data)
    assert table.shape == (3, 27)  # 6 summary + 20 frequencies + entropy
    assert list(table.index) == [10, 11, 12]


def test_load_data_labels_from_filename_and_removes_shared_ids(tmp_path):
    header = "Entry\tSequence\n"
    (tmp_path / "human_GPCR.txt").write_text(header + "P1\tAAAA\nP2\tCCCC\n")
    (tmp_path / "human_protein_kinase.txt").write_text(header + "P2\tCCCC\nP3\tDDDD\n")

    data = load_data(str(tmp_path))

    assert set(data["class"]) == {"GPCR", "protein_kinase"}  # "human_" stripped
    assert set(data["id"]) == {"P1", "P3"}  # P2 appears in both classes, so it is removed

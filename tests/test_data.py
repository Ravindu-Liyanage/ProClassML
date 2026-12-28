import pandas as pd
import pytest

from proclass.data import clean_dataset, label_from_filename, load_data

HEADER = "Entry\tSequence\n"


def test_load_data_labels_from_filename_and_removes_shared_ids(tmp_path):
    (tmp_path / "human_GPCR.txt").write_text(HEADER + "P1\tAAAA\nP2\tCCCC\n")
    (tmp_path / "human_protein_kinase.txt").write_text(HEADER + "P2\tCCCC\nP3\tDDDD\n")

    data = load_data(str(tmp_path))

    assert set(data["class"]) == {"GPCR", "protein_kinase"}  # "human_" stripped
    assert set(data["id"]) == {"P1", "P3"}  # P2 is in both classes, so it is removed


def test_load_data_custom_prefix_and_no_prefix(tmp_path):
    (tmp_path / "mouse_GPCR.txt").write_text(HEADER + "P1\tAAAA\n")
    assert set(load_data(str(tmp_path), strip_prefix="mouse_")["class"]) == {"GPCR"}
    assert set(load_data(str(tmp_path), strip_prefix="")["class"]) == {"mouse_GPCR"}
    assert label_from_filename("Data/human_GPCR.txt") == "GPCR"


def test_load_data_without_txt_files_raises_error(tmp_path):
    with pytest.raises(FileNotFoundError):
        load_data(str(tmp_path))


def test_clean_dataset_removes_empty_and_duplicate_sequences():
    raw = pd.DataFrame(
        {
            "id": ["a", "b", "c", "d"],
            "sequence": ["aacc", "AACC", "123", "DDEE"],  # b duplicates a; c is empty
            "class": ["x", "x", "y", "y"],
        }
    )
    cleaned, before = clean_dataset(raw)
    assert before == 4
    assert list(cleaned["id"]) == ["a", "d"]
    assert list(cleaned["sequence"]) == ["AACC", "DDEE"]

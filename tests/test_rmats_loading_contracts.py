"""Synthetic rMATS input and CLI parsing without running an analysis."""

import importlib.util
import sys
from pathlib import Path

import pytest


@pytest.fixture
def api():
    source = Path(__file__).resolve().parents[1] / "03_rmats/summarize.py"
    spec = importlib.util.spec_from_file_location("rmats_loading_api", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_tabular_loader_preserves_rmats_fields_and_count_vectors(api, tmp_path):
    path = tmp_path / "SE.MATS.JC.txt"
    path.write_text(
        "ID\tGeneID\tchr\texonStart_0base\texonEnd\tFDR\tIncLevelDifference\tIJC_SAMPLE_1\nrow1\tENSG1\tchr1\t10\t20\t0.01\t-0.2\t10,20\n"
    )
    result = api.load_rmats_file(str(path))
    assert result.to_dict("records") == [
        {
            "ID": "row1",
            "GeneID": "ENSG1",
            "chr": "chr1",
            "exonStart_0base": 10,
            "exonEnd": 20,
            "FDR": 0.01,
            "IncLevelDifference": -0.2,
            "IJC_SAMPLE_1": "10,20",
        }
    ]


def test_missing_rmats_table_returns_none_with_warning(api, tmp_path, capsys):
    assert api.load_rmats_file(tmp_path / "missing.txt") is None
    assert "Warning:" in capsys.readouterr().out


@pytest.mark.parametrize("contents", ["", 'ID\tGeneID\n1\t"unclosed\n'])
def test_unreadable_table_contents_return_none_with_diagnostic(
    api, tmp_path, capsys, contents
):
    path = tmp_path / "invalid.txt"
    path.write_text(contents)
    assert api.load_rmats_file(path) is None
    assert "Error loading" in capsys.readouterr().out


def test_cli_preserves_explicit_paths_and_converts_numeric_thresholds(api, monkeypatch):
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "summarize.py",
            "--input_dir",
            "synthetic-input",
            "--output_dir",
            "synthetic-output",
            "--fdr",
            "0.02",
            "--dPSI",
            "0.3",
        ],
    )
    result = api.parse_arguments()
    assert vars(result) == {
        "input_dir": "synthetic-input",
        "output_dir": "synthetic-output",
        "fdr": 0.02,
        "dPSI": 0.3,
    }


def test_cli_requires_an_input_directory_argument(api, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["summarize.py"])
    with pytest.raises(SystemExit) as error:
        api.parse_arguments()
    assert error.value.code == 2
    assert "--input_dir" in capsys.readouterr().err

import os
import sys

import pandas as pd
from pathlib import Path
import pytest

from prymer.models import Coordinate, Job, Result
from prymer.output import validate_output_path, write_output


def test_validiate_output_path_ok(tmp_path):
    assert validate_output_path(tmp_path) == tmp_path

def test_validiate_output_path_missing(tmp_path):
    with pytest.raises(FileNotFoundError):
        validate_output_path(str(tmp_path / "does_not_exist"))

# Test if writable
@pytest.mark.skipif(sys.platform == "win32" or os.geteuid() == 0,
                    reason="permision bits unreliable on Windows/as root")
def test_validate_output_path_not_writable(tmp_path):
    tmp_path.chmod(0o500) # r+x only
    try:
        with pytest.raises(PermissionError):
            validate_output_path(str(tmp_path))
    finally:
        tmp_path.chmod(0o700) # restore permission for cleanup

def test_write_output_includes_explain_and_snp_summary(tmp_path):
    job = Job(name="demo", start=Coordinate("chr1", 1000))
    result = Result(job, pairs={"PAIR_0": {"PRIMER_PAIR_PENALTY": 0.1}},
                    explain={"PRIMER_LEFT_EXPLAIN": "ok",
                             "PRIMER_RIGHT_EXPLAIN": "ok",
                             "PRIMER_PAIR_EXPLAIN": "considered 18, ok 5"},
                    snp_summary="demo: 36 variants found, 1 excluded (1 bp. 1% of template), "
                                "3 with no frequency data kept.")
    path = write_output(result, tmp_path)

    text = path.read_text(encoding="utf-8")
    assert "# PRIMER_PAIR_EXPLAIN: considered 18, ok 5" in text
    assert "# demo: 36 variants found" in text

    df = pd.read_csv(path, comment="#", index_col=0)
    assert df.loc["PRIMER_PAIR_PENALTY", "PAIR_0"] == 0.1
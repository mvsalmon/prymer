import pytest
from pathlib import Path

from prymer.cli import parse_args
from prymer.models import Settings
from prymer.snps import load_maf_manifest, _maf_source_index, check_maf_threshold

def test_read_sources(tmp_path):
    path = tmp_path / "sources.txt"
    path.write_text(
        "# Order of sources for MAF values found in dbSNP155\n"
        "1000Genomes\n"
        "dbGaP_PopFreq\n"
        "   # indented comment line\n"
        "TOPMED\n"
        "KOREAN\n"
        "SGDP_PRJ\n",
   )
    assert load_maf_manifest(path) == (
        "1000Genomes",
        "dbGaP_PopFreq",
        "TOPMED",
        "KOREAN",
        "SGDP_PRJ"
    )

def test_maf_manifest_matches_source_count():
    assert len(load_maf_manifest()) == 31

def test_maf_manifest_unique():
    sources = load_maf_manifest()
    assert len(sources) == len(set(sources))

def test_maf_manifest_gnomad_position():
    assert load_maf_manifest().index("GnomAD") == 12

def test_manifest_not_loaded_without_snp_check():
    args = parse_args(["-s", "chr1:10000"])
    assert args.maf_manifest is None

def test_manifest_not_loaded_for_any_source():
    args = parse_args(["-s", "chr1:10000", "--snp-check"])
    assert args.maf_manifest is None
    assert args.maf_source is None
    assert args.maf_threshold == 0.01

def test_snp_freq_requires_track(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["-s", "chr1:10000", "--snp-freq-cutoff", "0.01"])
        assert exc.value.code == 2
        assert "--snp-freq-cutoff" in capsys.readouterr().err

def test_maf_source_requires_track(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["-s", "chr1:10000", "--maf-source" "GnomAD"])
        assert exc.value.code == 2
        assert "--maf-source" in capsys.readouterr().err

def test_valid_maf_source(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["-s", "chr1:10000", "--maf-source", "GnomaD"])
        assert exc.value.code == 2
        assert "GnomaD" in capsys.readouterr().err

def test_manifest_loaded_for_named_source():
    args = parse_args(["-s", "chr1:10000", "--snp-check",
                       "--maf-source", "GnomAD", "TOPMED"])
    assert "GnomAD" in args.maf_manifest

def test_cutoff_default_applies_with_maf_source():
    args = parse_args(["-s", "chr1:10000", "--snp-check",
                       "--maf-source", "GnomAD"])
    assert args.maf_threshold == 0.01

def test_cutoff_default_applies_without_maf_source():
    args = parse_args(["-s", "chr1:10000", "--snp-check"])
    assert args.maf_threshold == 0.01

def test_user_value_overrides_maf_default():
    args = parse_args(["-s", "chr1:10000", "--snp-check",
                       "--maf-threshold", "0.001"])
    assert args.maf_threshold == 0.001



def test_maf_source_index():
    assert _maf_source_index("GnomAD", ["GnomAD"]) == 0

def test_missing_maf_field():
    var_record = {"minorAlleleFreq": "", "name": "rs1234", "class": "none"}
    assert check_maf_threshold(var_record, 0.01) == False

def test_any_maf_source_above_threshold():
    var_record = {"minorAlleleFreq": "-inf, 0.000199681, 0.235, 7.11744e-05,1.889e-05",
                  "name": "rs1234", "class": "none"}
    assert check_maf_threshold(var_record, 0.01) == True

def test_any_maf_source_below_threshold():
    var_record = {"minorAlleleFreq": "-inf, 0.000199681, 0.000235, 7.11744e-05,1.889e-05",
                  "name": "rs1234", "class": "none"}
    assert check_maf_threshold(var_record, 0.01) == False

def test_specific_maf_source_above_threshold():
    var_record = {"minorAlleleFreq": "-inf, 0.000199681, 0.235, 7.11744e-05,1.889e-05",
                  "name": "rs1234", "class": "none"}
    # Index 2 above threshold == TOPMED in manifest
    assert check_maf_threshold(var_record, 0.01,
                               maf_manifest=load_maf_manifest(), maf_source=["TOPMED"]) == True

def test_specific_maf_source_below_threshold():
    var_record = {"minorAlleleFreq": "-inf, 0.000199681, 0.0000235, 7.11744e-05,1.889e-05",
                  "name": "rs1234", "class": "none"}
    # Index 2 == TOPMED in manifest
    assert check_maf_threshold(var_record, 0.01,
                               maf_manifest=load_maf_manifest(), maf_source=["TOPMED"]) == False

def test_multi_maf_source_above_threshold():
    var_record = {"minorAlleleFreq": "0.34, 0.000199681, 0.235, 7.11744e-05,1.889e-05",
                  "name": "rs1234", "class": "none"}
    sources = ["TOPMED", "1000Genomes"]
    # Index 0, 2 above threshold == 1000Genomes, TOPMED in manifest
    assert check_maf_threshold(var_record, 0.01,
                               maf_manifest=load_maf_manifest(), maf_source=sources) == True

def test_multi_maf_source_below_threshold():
    var_record = {"minorAlleleFreq": "-inf, 0.000199681, 0.000235, 7.11744e-05,1.889e-05",
                  "name": "rs1234", "class": "none"}
    sources = ["TOPMED", "1000Genomes"]
    # Index 0, 2 == 1000Genomes, TOPMED in manifest
    assert check_maf_threshold(var_record, 0.01,
                               maf_manifest=load_maf_manifest(), maf_source=sources) == False

def test_mixed_maf_source_above_threshold():
    var_record = {"minorAlleleFreq": "0.11, 0.000199681, -inf, 7.11744e-05,1.889e-05",
                  "name": "rs1234", "class": "none"}
    sources = ["TOPMED", "1000Genomes"]
    # Index 0 above threshold == 1000Genomes, index 2 below == TOPMED.
    assert check_maf_threshold(var_record, 0.01,
                               maf_manifest=load_maf_manifest(), maf_source=sources) == True
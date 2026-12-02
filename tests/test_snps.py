"""Tests for prymer.snps, the SNP-related CLI options, and the SNP step of the pipeline.

Expects the real UCSC dbSnp155 response saved at tests/data/dbsnps.json
(move it from the repo root). Its query window is chr2:233760426-233760525.
"""

import copy
import json
import logging
from pathlib import Path

import primer3
import pytest

from prymer.cli import parse_args, settings_from_args
from prymer.models import Coordinate, Job, Settings
from prymer.pipeline import run_job
from prymer.snps import (
    DBSNP_TRACK,
    SnpFilterResult,
    add_excluded_regions,
    exceeds_maf_threshold,
    load_maf_manifest,
    merge_regions,
    parse_mafs,
    resolve_maf_sources,
    snp_exclusion_regions,
)
from prymer.ucsc import build_ucsc_track_url

# Window covered by tests/data/dbsnps.json (0-based, half-open)
WIN_START = 233_760_426
WIN_END = 233_760_525

# Positions in the packaged MAF manifest (verified by test_manifest_known_positions)
N_SOURCES = 31
KG1000, TOPMED, SGDP, GNOMAD = 0, 2, 4, 12


# --------------------------------------------------------------------------- #
# Fixtures and helpers
# --------------------------------------------------------------------------- #

@pytest.fixture
def dbsnp_records():
    path = Path(__file__).parent / "data" / "dbsnps.json"
    return json.loads(path.read_text())["dbSnp155"]


def by_name(records: list[dict], name: str) -> dict:
    return next(r for r in records if r["name"] == name)


def make_record(maf: dict[int, float] | None = None, *, name="rs1", start=1000, end=1001,
                n_sources=N_SOURCES, var_class="snv") -> dict:
    """Build a minimal UCSC-style record.
    maf maps source index -> frequency; every other source is '-inf' (no data).
    maf=None gives an empty string, as UCSC does for variants with no frequency data.
    The string ends with a trailing comma, exactly like real UCSC output."""
    if maf is None:
        maf_string = ""
    else:
        values = ["-inf"] * n_sources
        for index, value in maf.items():
            values[index] = repr(value)
        maf_string = ",".join(values) + ","
    return {"name": name, "class": var_class, "chromStart": start, "chromEnd": end,
            "minorAlleleFreq": maf_string}


# --------------------------------------------------------------------------- #
# MAF manifest
# --------------------------------------------------------------------------- #

def test_read_sources(tmp_path):
    path = tmp_path / "sources.txt"
    path.write_text(
        "# Order of sources for MAF values found in dbSNP155\n"
        "1000Genomes\n"
        "dbGaP_PopFreq\n"
        "   # indented comment line\n"
        "TOPMED\n"
        "\n"
        "KOREAN\n"
        "SGDP_PRJ\n",
    )
    assert load_maf_manifest(path) == ("1000Genomes", "dbGaP_PopFreq", "TOPMED", "KOREAN", "SGDP_PRJ")


def test_maf_manifest_matches_source_count():
    assert len(load_maf_manifest()) == N_SOURCES


def test_maf_manifest_unique():
    sources = load_maf_manifest()
    assert len(sources) == len(set(sources))


@pytest.mark.parametrize("name, index", [("1000Genomes", KG1000), ("TOPMED", TOPMED),
                                         ("SGDP_PRJ", SGDP), ("GnomAD", GNOMAD)])
def test_manifest_known_positions(name, index):
    assert load_maf_manifest().index(name) == index


def test_manifest_matches_real_record_layout(dbsnp_records):
    # Drift check: if a dbSNP release changes the number of sources, this fails loudly.
    manifest_len = len(load_maf_manifest())
    with_freq = [r for r in dbsnp_records if r["freqSourceCount"] > 0]
    assert with_freq
    for rec in with_freq:
        assert rec["freqSourceCount"] == manifest_len
        assert len(parse_mafs(rec["minorAlleleFreq"])) == manifest_len


def test_dbsnp_track_constant():
    assert DBSNP_TRACK == "dbSnp155"


# --------------------------------------------------------------------------- #
# resolve_maf_sources
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("names", [None, []])
def test_resolve_no_sources_means_any(names):
    assert resolve_maf_sources(names, load_maf_manifest()) is None


def test_resolve_names_to_indices():
    assert resolve_maf_sources(["GnomAD"], load_maf_manifest()) == (GNOMAD,)


def test_resolve_preserves_user_order():
    assert resolve_maf_sources(["GnomAD", "1000Genomes", "TOPMED"],
                               load_maf_manifest()) == (GNOMAD, KG1000, TOPMED)


def test_resolve_unknown_source_raises():
    with pytest.raises(ValueError, match="GnomaD"):
        resolve_maf_sources(["GnomaD"], load_maf_manifest())


# --------------------------------------------------------------------------- #
# parse_mafs
# --------------------------------------------------------------------------- #

def test_parse_mafs_basic():
    assert parse_mafs("0.03,-inf,,1e-05,") == [0.03, None, None, 1e-05]


def test_parse_mafs_empty_string():
    assert parse_mafs("") == []


def test_parse_mafs_no_trailing_comma():
    assert parse_mafs("0.1,0.2") == [0.1, 0.2]


def test_parse_mafs_strips_only_one_trailing_comma():
    # The last position is genuinely empty. Stripping both commas would drop a source.
    assert parse_mafs("0.1,,") == [0.1, None]


def test_parse_mafs_keeps_middle_gap_in_position():
    # An empty token in the middle must stay a placeholder, or later sources shift left.
    assert parse_mafs("0.1,,0.3,") == [0.1, None, 0.3]


def test_parse_mafs_real_record(dbsnp_records):
    rec = by_name(dbsnp_records, "rs34526305")
    mafs = parse_mafs(rec["minorAlleleFreq"])
    assert len(mafs) == N_SOURCES
    assert mafs[SGDP] == 0.5
    assert mafs[3] is None          # KOREAN: -inf


# --------------------------------------------------------------------------- #
# exceeds_maf_threshold
# --------------------------------------------------------------------------- #

def test_no_frequency_data_returns_none():
    assert exceeds_maf_threshold(make_record(None), 0.01) is None


def test_any_source_above_threshold():
    assert exceeds_maf_threshold(make_record({TOPMED: 0.235}), 0.01) is True


def test_all_sources_below_threshold():
    rec = make_record({KG1000: 0.0002, TOPMED: 0.0002, GNOMAD: 0.00007})
    assert exceeds_maf_threshold(rec, 0.01) is False


def test_threshold_is_strict():
    assert exceeds_maf_threshold(make_record({TOPMED: 0.01}), 0.01) is False
    assert exceeds_maf_threshold(make_record({TOPMED: 0.0100001}), 0.01) is True


def test_zero_frequency_is_known_not_missing():
    # 0 is a real observation (variant seen, MAF 0), unlike -inf
    assert exceeds_maf_threshold(make_record({TOPMED: 0.0}), 0.01) is False


def test_specific_source_above_threshold():
    rec = make_record({TOPMED: 0.235})
    assert exceeds_maf_threshold(rec, 0.01, source_indices=(TOPMED,)) is True


def test_specific_source_ignores_other_sources():
    # High frequency only in TOPMED; asking about GnomAD must not see it.
    rec = make_record({TOPMED: 0.235, GNOMAD: 0.0001})
    assert exceeds_maf_threshold(rec, 0.01, source_indices=(GNOMAD,)) is False


def test_multiple_sources_any_above():
    rec = make_record({KG1000: 0.34, TOPMED: 0.0002})
    assert exceeds_maf_threshold(rec, 0.01, source_indices=(TOPMED, KG1000)) is True


def test_multiple_sources_all_below():
    rec = make_record({KG1000: 0.0002, TOPMED: 0.0002})
    assert exceeds_maf_threshold(rec, 0.01, source_indices=(TOPMED, KG1000)) is False


def test_only_missing_in_considered_sources_returns_none():
    # Frequency exists in TOPMED, but we only consider GnomAD, which has none.
    rec = make_record({TOPMED: 0.5})
    assert exceeds_maf_threshold(rec, 0.01, source_indices=(GNOMAD,)) is None


def test_length_mismatch_raises():
    rec = make_record({0: 0.5}, n_sources=5, name="rs999")
    with pytest.raises(ValueError, match="rs999.*manifest lists 31"):
        exceeds_maf_threshold(rec, 0.01)


def test_expected_sources_override():
    rec = make_record({0: 0.5}, n_sources=5)
    assert exceeds_maf_threshold(rec, 0.01, expected_sources=5) is True


def test_missing_field_treated_as_no_data():
    assert exceeds_maf_threshold({"name": "rs1", "class": "snv"}, 0.01) is None


def test_tiny_cohort_drives_any_source_exclusion(dbsnp_records):
    # rs34526305: 0.5 in SGDP (tiny cohort), but ~0.002 in TOPMED and ~0.0015 in GnomAD.
    rec = by_name(dbsnp_records, "rs34526305")
    assert exceeds_maf_threshold(rec, 0.01) is True
    assert exceeds_maf_threshold(rec, 0.01, source_indices=(SGDP,)) is True
    assert exceeds_maf_threshold(rec, 0.01, source_indices=(TOPMED,)) is False
    assert exceeds_maf_threshold(rec, 0.01, source_indices=(GNOMAD,)) is False


def test_boundary_between_topmed_and_gnomad(dbsnp_records):
    # rs4148323: TOPMED 0.010023 (just over 0.01), GnomAD 0.00891037 (just under)
    rec = by_name(dbsnp_records, "rs4148323")
    assert exceeds_maf_threshold(rec, 0.01, source_indices=(TOPMED,)) is True
    assert exceeds_maf_threshold(rec, 0.01, source_indices=(GNOMAD,)) is False


def test_rare_real_variant_not_excluded(dbsnp_records):
    # rs747942373: highest frequency ~1e-4
    assert exceeds_maf_threshold(by_name(dbsnp_records, "rs747942373"), 0.01) is False


@pytest.mark.parametrize("name", ["rs1336419159", "rs937258833", "rs797046090"])
def test_real_variants_without_frequency(dbsnp_records, name):
    assert exceeds_maf_threshold(by_name(dbsnp_records, name), 0.01) is None


# --------------------------------------------------------------------------- #
# merge_regions
# --------------------------------------------------------------------------- #

def test_merge_empty():
    assert merge_regions([]) == []


def test_merge_single():
    assert merge_regions([[10, 5]]) == [[10, 5]]


def test_merge_disjoint():
    assert merge_regions([[10, 5], [20, 5]]) == [[10, 5], [20, 5]]


def test_merge_overlapping():
    assert merge_regions([[10, 5], [12, 5]]) == [[10, 7]]


def test_merge_adjacent():
    # [10, 15) and [15, 20) touch, so they become one region
    assert merge_regions([[10, 5], [15, 5]]) == [[10, 10]]


def test_merge_gap_of_one_base_not_merged():
    assert merge_regions([[10, 5], [16, 5]]) == [[10, 5], [16, 5]]


def test_merge_nested_keeps_outer_extent():
    assert merge_regions([[10, 10], [12, 2]]) == [[10, 10]]


def test_merge_unsorted_input():
    assert merge_regions([[30, 5], [10, 5]]) == [[10, 5], [30, 5]]


def test_merge_chain_of_overlaps():
    assert merge_regions([[0, 5], [4, 5], [8, 5]]) == [[0, 13]]


def test_merge_identical_regions():
    assert merge_regions([[10, 5], [10, 5]]) == [[10, 5]]


def test_merge_does_not_modify_input():
    original = [[30, 5], [10, 5], [12, 5]]
    snapshot = copy.deepcopy(original)
    merge_regions(original)
    assert original == snapshot


# --------------------------------------------------------------------------- #
# add_excluded_regions
# --------------------------------------------------------------------------- #

def test_add_nothing_returns_tags_unchanged():
    tags = {"SEQUENCE_TARGET": [100, 1]}
    assert add_excluded_regions(tags, []) == tags
    assert "SEQUENCE_EXCLUDED_REGION" not in add_excluded_regions(tags, [])


def test_add_regions_to_empty_tags():
    assert add_excluded_regions({}, [[5, 1]]) == {"SEQUENCE_EXCLUDED_REGION": [[5, 1]]}


def test_add_merges_with_flat_user_region():
    # A single user region parses to a flat [start, length]
    tags = {"SEQUENCE_EXCLUDED_REGION": [50, 10]}
    assert add_excluded_regions(tags, [[5, 1]])["SEQUENCE_EXCLUDED_REGION"] == [[5, 1], [50, 10]]


def test_add_merges_with_nested_user_regions():
    tags = {"SEQUENCE_EXCLUDED_REGION": [[50, 10], [80, 5]]}
    result = add_excluded_regions(tags, [[5, 1]])
    assert result["SEQUENCE_EXCLUDED_REGION"] == [[5, 1], [50, 10], [80, 5]]


def test_add_merges_overlap_between_user_and_snp_regions():
    tags = {"SEQUENCE_EXCLUDED_REGION": [50, 10]}
    assert add_excluded_regions(tags, [[55, 10]])["SEQUENCE_EXCLUDED_REGION"] == [[50, 15]]


def test_flat_user_region_is_normalised_even_with_no_snps():
    tags = {"SEQUENCE_EXCLUDED_REGION": [50, 10]}
    assert add_excluded_regions(tags, [])["SEQUENCE_EXCLUDED_REGION"] == [[50, 10]]


def test_add_preserves_other_tags():
    tags = {"SEQUENCE_TARGET": [100, 1], "SEQUENCE_ID": "x"}
    result = add_excluded_regions(tags, [[5, 1]])
    assert result["SEQUENCE_TARGET"] == [100, 1]
    assert result["SEQUENCE_ID"] == "x"


def test_add_does_not_modify_input():
    tags = {"SEQUENCE_EXCLUDED_REGION": [[50, 10]]}
    snapshot = copy.deepcopy(tags)
    add_excluded_regions(tags, [[5, 1]])
    assert tags == snapshot


# --------------------------------------------------------------------------- #
# SnpFilterResult
# --------------------------------------------------------------------------- #

def test_excluded_bp_sums_region_lengths():
    result = SnpFilterResult(regions=[[1, 3], [10, 2]], n_variants=4, n_excluded=2, n_no_frequency=0)
    assert result.excluded_bp == 5


def test_excluded_bp_empty():
    assert SnpFilterResult([], 0, 0, 0).excluded_bp == 0


# --------------------------------------------------------------------------- #
# snp_exclusion_regions: synthetic records
# --------------------------------------------------------------------------- #

def test_no_records():
    result = snp_exclusion_regions([], 1000, 1100, 0.01)
    assert result == SnpFilterResult([], 0, 0, 0)


def test_common_variant_becomes_template_relative_region():
    rec = make_record({TOPMED: 0.2}, start=1010, end=1011)
    assert snp_exclusion_regions([rec], 1000, 1100, 0.01).regions == [[10, 1]]


def test_rare_variant_ignored():
    rec = make_record({TOPMED: 0.0001}, start=1010, end=1011)
    result = snp_exclusion_regions([rec], 1000, 1100, 0.01)
    assert result.regions == []
    assert result.n_excluded == 0


def test_multi_base_variant_length():
    rec = make_record({TOPMED: 0.2}, start=1010, end=1015)
    assert snp_exclusion_regions([rec], 1000, 1100, 0.01).regions == [[10, 5]]


def test_adjacent_variants_are_merged():
    recs = [make_record({TOPMED: 0.2}, name="a", start=1001, end=1002),
            make_record({TOPMED: 0.2}, name="b", start=1002, end=1003)]
    result = snp_exclusion_regions(recs, 1000, 1100, 0.01)
    assert result.regions == [[1, 2]]
    assert result.n_excluded == 2        # two variants, one merged region


def test_unsorted_records_are_handled():
    recs = [make_record({TOPMED: 0.2}, name="b", start=1050, end=1051),
            make_record({TOPMED: 0.2}, name="a", start=1010, end=1011)]
    assert snp_exclusion_regions(recs, 1000, 1100, 0.01).regions == [[10, 1], [50, 1]]


def test_insertion_excludes_flanking_bases():
    # Zero-length insertion between bases 1010 and 1011 -> exclude 1009..1011
    rec = make_record({TOPMED: 0.2}, start=1010, end=1010)
    assert snp_exclusion_regions([rec], 1000, 1100, 0.01).regions == [[9, 2]]


def test_variant_straddling_window_start_is_clipped():
    rec = make_record({TOPMED: 0.2}, start=998, end=1002)
    assert snp_exclusion_regions([rec], 1000, 1100, 0.01).regions == [[0, 2]]


def test_variant_straddling_window_end_is_clipped():
    rec = make_record({TOPMED: 0.2}, start=1098, end=1103)
    assert snp_exclusion_regions([rec], 1000, 1100, 0.01).regions == [[98, 2]]


def test_variant_entirely_outside_window_is_dropped():
    rec = make_record({TOPMED: 0.2}, start=900, end=905)
    result = snp_exclusion_regions([rec], 1000, 1100, 0.01)
    assert result.regions == []


def test_insertion_at_window_edge_is_clipped():
    rec = make_record({TOPMED: 0.2}, start=1000, end=1000)   # becomes 999..1001, clipped to 1000..1001
    assert snp_exclusion_regions([rec], 1000, 1100, 0.01).regions == [[0, 1]]


def test_no_frequency_variants_are_kept_and_counted():
    recs = [make_record(None, name="nofreq", start=1010, end=1011),
            make_record({TOPMED: 0.2}, name="common", start=1020, end=1021)]
    result = snp_exclusion_regions(recs, 1000, 1100, 0.01)
    assert result.regions == [[20, 1]]
    assert (result.n_variants, result.n_excluded, result.n_no_frequency) == (2, 1, 1)


def test_source_indices_change_outcome():
    rec = make_record({TOPMED: 0.2, GNOMAD: 0.0001}, start=1010, end=1011)
    assert snp_exclusion_regions([rec], 1000, 1100, 0.01).regions == [[10, 1]]
    assert snp_exclusion_regions([rec], 1000, 1100, 0.01, source_indices=(GNOMAD,)).regions == []


def test_malformed_maf_string_raises():
    rec = make_record({0: 0.5}, n_sources=5)
    with pytest.raises(ValueError, match="manifest lists"):
        snp_exclusion_regions([rec], 1000, 1100, 0.01)


# --------------------------------------------------------------------------- #
# snp_exclusion_regions: real dbSnp155 response (tests/data/dbsnps.json)
# --------------------------------------------------------------------------- #

def test_real_data_counts(dbsnp_records):
    result = snp_exclusion_regions(dbsnp_records, WIN_START, WIN_END, 0.01)
    assert result.n_variants == 36
    assert result.n_excluded == 5
    assert result.n_no_frequency == 3


def test_real_data_any_source_regions(dbsnp_records):
    # Excluded: rs34526305 (chromStart ...427), rs149071335 (...445), rs770426284 (...447),
    # rs4148323 (...497) and rs534361076 (...501), all offset by the window start.
    result = snp_exclusion_regions(dbsnp_records, WIN_START, WIN_END, 0.01)
    assert result.regions == [[1, 1], [19, 1], [21, 1], [71, 1], [75, 1]]
    assert result.excluded_bp == 5


def test_real_data_common_variant_offset(dbsnp_records):
    # rs4148323: chromStart 233760497 - window start 233760426 = 71
    result = snp_exclusion_regions(dbsnp_records, WIN_START, WIN_END, 0.01)
    assert [71, 1] in result.regions


def test_real_data_rare_variant_not_excluded(dbsnp_records):
    # rs747942373 sits at chromStart 233760428 -> offset 2
    result = snp_exclusion_regions(dbsnp_records, WIN_START, WIN_END, 0.01)
    assert [2, 1] not in result.regions


def test_real_data_no_frequency_variants_are_kept(dbsnp_records):
    # Includes rs797046090, a ClinVar-pathogenic delins with no frequency data.
    result = snp_exclusion_regions(dbsnp_records, WIN_START, WIN_END, 0.01)
    for start in (233760457, 233760498, 233760524):
        assert [start - WIN_START, 1] not in result.regions


def test_real_data_gnomad_only_finds_nothing_at_default(dbsnp_records):
    result = snp_exclusion_regions(dbsnp_records, WIN_START, WIN_END, 0.01, source_indices=(GNOMAD,))
    assert result.regions == []
    assert result.n_excluded == 0


def test_real_data_gnomad_only_with_lower_threshold(dbsnp_records):
    # rs4148323 has GnomAD 0.00891; nothing else reaches 0.005 in GnomAD
    result = snp_exclusion_regions(dbsnp_records, WIN_START, WIN_END, 0.005, source_indices=(GNOMAD,))
    assert result.regions == [[71, 1]]


def test_real_data_topmed_only(dbsnp_records):
    # Only rs4148323 (0.010023) is above 0.01 in TOPMED
    result = snp_exclusion_regions(dbsnp_records, WIN_START, WIN_END, 0.01, source_indices=(TOPMED,))
    assert result.regions == [[71, 1]]


def test_real_data_lower_threshold_excludes_more(dbsnp_records):
    strict = snp_exclusion_regions(dbsnp_records, WIN_START, WIN_END, 0.01)
    loose = snp_exclusion_regions(dbsnp_records, WIN_START, WIN_END, 0.0001)
    assert loose.n_excluded > strict.n_excluded
    assert loose.excluded_bp > strict.excluded_bp


# --------------------------------------------------------------------------- #
# CLI options
# --------------------------------------------------------------------------- #

def test_maf_threshold_requires_snp_check(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["-s", "chr1:10000", "--maf-threshold", "0.001"])
    assert exc.value.code == 2
    assert "--maf-threshold requires --snp-check" in capsys.readouterr().err


def test_maf_source_requires_snp_check(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["-s", "chr1:10000", "--maf-source", "GnomAD"])
    assert exc.value.code == 2
    assert "--maf-source requires --snp-check" in capsys.readouterr().err


def test_unknown_maf_source_rejected(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["-s", "chr1:10000", "--snp-check", "--maf-source", "GnomaD"])
    assert exc.value.code == 2
    assert "GnomaD" in capsys.readouterr().err


def test_bare_maf_source_rejected(capsys):
    # nargs="+" means '--maf-source' with no values is an error, not "any source"
    with pytest.raises(SystemExit) as exc:
        parse_args(["-s", "chr1:10000", "--snp-check", "--maf-source"])
    assert exc.value.code == 2
    assert "expected at least one argument" in capsys.readouterr().err


@pytest.mark.parametrize("bad", ["-0.1", "1.5"])
def test_maf_threshold_must_be_a_frequency(bad, capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["-s", "chr1:10000", "--snp-check", "--maf-threshold", bad])
    assert exc.value.code == 2
    assert "--maf-threshold must be between 0 and 1" in capsys.readouterr().err


def test_no_snp_options_by_default():
    args = parse_args(["-s", "chr1:10000"])
    assert args.snp_check is False
    assert args.maf_threshold is None
    assert args.maf_source is None


def test_threshold_default_applies_with_snp_check():
    assert parse_args(["-s", "chr1:10000", "--snp-check"]).maf_threshold == 0.01


def test_threshold_default_applies_with_maf_source():
    args = parse_args(["-s", "chr1:10000", "--snp-check", "--maf-source", "GnomAD"])
    assert args.maf_threshold == 0.01


def test_user_threshold_overrides_default():
    args = parse_args(["-s", "chr1:10000", "--snp-check", "--maf-threshold", "0.001"])
    assert args.maf_threshold == 0.001


def test_multiple_maf_sources_parsed():
    args = parse_args(["-s", "chr1:10000", "--snp-check", "--maf-source", "GnomAD", "TOPMED"])
    assert args.maf_source == ["GnomAD", "TOPMED"]


def test_settings_resolve_sources_to_indices(tmp_path):
    args = parse_args(["-s", "chr1:10000", "--snp-check", "--maf-source", "GnomAD", "TOPMED",
                       "-o", str(tmp_path)])
    settings = settings_from_args(args)
    assert settings.snp_check is True
    assert settings.maf_threshold == 0.01
    assert settings.maf_source_indices == (GNOMAD, TOPMED)


def test_settings_any_source_is_none(tmp_path):
    args = parse_args(["-s", "chr1:10000", "--snp-check", "-o", str(tmp_path)])
    assert settings_from_args(args).maf_source_indices is None


def test_settings_without_snp_check(tmp_path):
    settings = settings_from_args(parse_args(["-s", "chr1:10000", "-o", str(tmp_path)]))
    assert settings.snp_check is False
    assert settings.maf_threshold is None
    assert settings.maf_source_indices is None


# --------------------------------------------------------------------------- #
# Pipeline: SNP step of run_job (no network, primer3 stubbed)
# --------------------------------------------------------------------------- #

@pytest.fixture
def captured(monkeypatch):
    """Replace primer3.design_primers and record what run_job passes to it."""
    store = {}

    def fake(seq_args, global_args):
        store["seq_args"] = seq_args
        store["global_args"] = global_args
        return {"PRIMER_PAIR_EXPLAIN": "ok"}

    monkeypatch.setattr(primer3, "design_primers", fake)
    return store


def fake_fetch(url, timeout=10):
    return "A" * 200


def locus_job(**kwargs) -> Job:
    # Single locus chr1:1000 with seq_len 100 -> template window chr1:900-1100
    return Job(name="t", start=Coordinate("chr1", 1000), seq_len=100, **kwargs)


def snp_settings(**kwargs) -> Settings:
    return Settings("hg38", Path("."), {}, snp_check=True, maf_threshold=0.01, **kwargs)


def test_pipeline_excludes_common_snp(captured):
    records = [make_record({GNOMAD: 0.2}, start=950, end=951)]
    run_job(locus_job(), snp_settings(), fetch=fake_fetch, fetch_snps_fn=lambda url, track: records)
    assert captured["seq_args"]["SEQUENCE_EXCLUDED_REGION"] == [[50, 1]]


def test_pipeline_requests_dbsnp_track_for_template_window(captured):
    calls = []

    def fake_snps(url, track):
        calls.append((url, track))
        return []

    run_job(locus_job(), snp_settings(), fetch=fake_fetch, fetch_snps_fn=fake_snps)
    assert calls == [(build_ucsc_track_url("hg38", DBSNP_TRACK, "chr1", 900, 1100), DBSNP_TRACK)]


def test_pipeline_no_excluded_region_tag_when_nothing_to_exclude(captured):
    records = [make_record({GNOMAD: 0.0001}, start=950, end=951)]
    run_job(locus_job(), snp_settings(), fetch=fake_fetch, fetch_snps_fn=lambda url, track: records)
    assert "SEQUENCE_EXCLUDED_REGION" not in captured["seq_args"]


def test_pipeline_respects_source_indices(captured):
    records = [make_record({TOPMED: 0.2, GNOMAD: 0.0001}, start=950, end=951)]
    run_job(locus_job(), snp_settings(maf_source_indices=(GNOMAD,)),
            fetch=fake_fetch, fetch_snps_fn=lambda url, track: records)
    assert "SEQUENCE_EXCLUDED_REGION" not in captured["seq_args"]


def test_pipeline_merges_with_user_excluded_region(captured):
    records = [make_record({GNOMAD: 0.2}, start=950, end=951)]
    job = locus_job(p3_seq_tags={"SEQUENCE_EXCLUDED_REGION": [10, 5]})
    run_job(job, snp_settings(), fetch=fake_fetch, fetch_snps_fn=lambda url, track: records)
    assert captured["seq_args"]["SEQUENCE_EXCLUDED_REGION"] == [[10, 5], [50, 1]]


def test_pipeline_does_not_fetch_snps_when_disabled(captured):
    def must_not_be_called(url, track):
        raise AssertionError("fetch_snps should not be called when snp_check is False")

    settings = Settings("hg38", Path("."), {})
    run_job(locus_job(), settings, fetch=fake_fetch, fetch_snps_fn=must_not_be_called)
    assert "SEQUENCE_EXCLUDED_REGION" not in captured["seq_args"]


def test_pipeline_skips_snp_check_for_sv_jobs(captured, caplog):
    def must_not_be_called(url, track):
        raise AssertionError("fetch_snps should not be called for SV jobs")

    job = Job(name="sv", start=Coordinate("chr1", 1000), end=Coordinate("chr1", 5000),
              sv=True, seq_len=500)
    with caplog.at_level(logging.WARNING, logger="prymer.pipeline"):
        run_job(job, snp_settings(), fetch=lambda url, timeout=10: "A" * 500,
                fetch_snps_fn=must_not_be_called)
    assert "not supported" in caplog.text
    assert "SEQUENCE_EXCLUDED_REGION" not in captured["seq_args"]


def test_pipeline_logs_filter_summary(captured, caplog):
    records = [make_record({GNOMAD: 0.2}, start=950, end=951)]
    with caplog.at_level(logging.INFO, logger="prymer.pipeline"):
        run_job(locus_job(), snp_settings(), fetch=fake_fetch, fetch_snps_fn=lambda url, track: records)
    assert "1 excluded" in caplog.text
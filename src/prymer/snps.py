"""Functions related to checking the template region for SNPs.
Currently, only dbSnp155 supported
    UCSC dbSnp155 records --> exceeds_maf_threshold() --> template-relative
    [start, length] regions --> merge_regions() --> primer3 SEQUENCE_EXCLUDED_REGION
"""

import logging
from dataclasses import dataclass
from functools import lru_cache
from importlib.resources import files
from pathlib import Path

logger = logging.getLogger(__name__)

# The MAF manifest (data/MAF.txt) describes dbSNP 155 specifically, so the track is a
# constant rather than a user option.
DBSNP_TRACK = "dbSnp155"

# UCSC writes "no frequency from this source" as -inf (or an empty token).
_MISSING_TOKENS = frozenset({"", "-inf"})


# --------------------------------------------------------------------------- #
# MAF manifest and source handling
# --------------------------------------------------------------------------- #

def load_maf_manifest(path: Path | None = None) -> tuple[str, ...]:
    """Load the MAF manifest: the sources of the MAF values in the UCSC dbSNP155 track,
    in the order they appear in each record's minorAlleleFreq string.
    Parameters:
        path: Optional path to a manifest file. Defaults to the packaged data/MAF.txt.
    Returns:
        Tuple of MAF source names. Blank lines and '#' comment lines are ignored.
    """
    if path is None:
        text = (files("prymer") / "data" / "MAF.txt").read_text(encoding="utf-8")
    else:
        text = Path(path).read_text(encoding="utf-8")
    return tuple(
        line.strip()
        for line in text.splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    )


@lru_cache(maxsize=1)
def _packaged_source_count() -> int:
    """Number of MAF sources in the packaged manifest (cached: the file never changes at runtime)."""
    return len(load_maf_manifest())


def resolve_maf_sources(names: list[str] | None, manifest: tuple[str, ...]) -> tuple[int, ...] | None:
    """Convert MAF source names to manifest indices. Call once, at the program boundary.
    Parameters:
        names: Source names given by the user, or None/empty for 'any source'.
        manifest: Ordered tuple of MAF source names.
    Returns:
        Tuple of indices, or None meaning 'consider every source'.
    Raises:
        ValueError: If any name is not in the manifest.
    """
    if not names:
        return None
    unknown = [n for n in names if n not in manifest]
    if unknown:
        raise ValueError(f"Unknown MAF source(s): {', '.join(unknown)}. Valid sources: {', '.join(manifest)}.")
    return tuple(manifest.index(n) for n in names)


# --------------------------------------------------------------------------- #
# MAF parsing and thresholding
# --------------------------------------------------------------------------- #

def parse_mafs(raw: str) -> list[float | None]:
    """Parse a UCSC minorAlleleFreq string, preserving source positions.

    '0.03,-inf,,1e-05,' -> [0.03, None, None, 1e-05]

    Position i corresponds to source i in the manifest, so tokens must never be dropped or
    reordered. Exactly one trailing comma is removed (UCSC always writes one); missing values
    (-inf or empty) become None.
    """
    if not raw:
        return []
    if raw.endswith(","):
        raw = raw[:-1]  # exactly one; rstrip(",") would remove several and shift positions
    return [None if tok.strip() in _MISSING_TOKENS else float(tok) for tok in raw.split(",")]


def exceeds_maf_threshold(record: dict,
                          threshold: float,
                          source_indices: tuple[int, ...] | None = None,
                          expected_sources: int | None = None) -> bool | None:
    """Decide whether a variant is common enough to be excluded from primer binding regions.
    Parameters:
        record: One UCSC dbSnp155 variant record.
        threshold: MAF cutoff. A variant is excluded if a considered source is strictly above it.
        source_indices: Manifest indices of the sources to consider. None means any source.
        expected_sources: Number of values expected in the MAF string. Defaults to the packaged
            manifest size. A mismatch raises, because positions would no longer map to sources.
    Returns:
        True  -> exclude (a considered source is above the threshold)
        False -> keep (frequencies are known and none exceeds the threshold)
        None  -> no frequency data in any considered source (policy: keep, but report separately)
    Raises:
        ValueError: If the MAF string length does not match the manifest.
    """
    mafs = parse_mafs(record.get("minorAlleleFreq", ""))
    if not mafs:
        return None

    expected = expected_sources if expected_sources is not None else _packaged_source_count()
    if len(mafs) != expected:
        raise ValueError(
            f"{record.get('name', '?')}: {len(mafs)} MAF values but the manifest lists {expected} sources. "
            "The dbSNP track layout may have changed; update data/MAF.txt."
        )

    considered = mafs if source_indices is None else [mafs[i] for i in source_indices]
    known = [m for m in considered if m is not None]
    if not known:
        return None
    return any(m > threshold for m in known)


# --------------------------------------------------------------------------- #
# Region construction
# --------------------------------------------------------------------------- #

def merge_regions(regions: list[list[int]]) -> list[list[int]]:
    """Merge overlapping or adjacent [start, length] regions.
    Sort by start; if the next region begins at or before the end of the current one,
    extend the current one, otherwise start a new one. Does not modify its input."""
    merged: list[list[int]] = []
    for start, length in sorted((r[0], r[1]) for r in regions):
        end = start + length
        if merged and start <= merged[-1][0] + merged[-1][1]:
            prev = merged[-1]  # a reference into `merged`, so this mutates `merged`
            prev[1] = max(prev[0] + prev[1], end) - prev[0]
        else:
            merged.append([start, length])
    return merged


@dataclass(frozen=True)
class SnpFilterResult:
    """Outcome of SNP filtering for one template window."""
    regions: list[list[int]]   # merged template-relative [start, length] regions
    n_variants: int            # variants fetched from UCSC
    n_excluded: int            # variants judged common enough to exclude
    n_no_frequency: int        # variants with no usable frequency (kept)

    @property
    def excluded_bp(self) -> int:
        """Total template bases covered by the exclusion regions."""
        return sum(length for _, length in self.regions)


def snp_exclusion_regions(records: list[dict],
                          win_start: int,
                          win_end: int,
                          threshold: float,
                          source_indices: tuple[int, ...] | None = None,
                          expected_sources: int | None = None) -> SnpFilterResult:
    """Convert UCSC variant records into template-relative exclusion regions for primer3.
    Parameters:
        records: Variant records from the UCSC dbSnp155 track.
        win_start: Genomic (0-based) start of the template window.
        win_end: Genomic end of the template window (half-open).
        threshold: MAF cutoff (see exceeds_maf_threshold).
        source_indices: Manifest indices of the sources to consider, or None for any.
        expected_sources: Passed through to exceeds_maf_threshold.
    Returns:
        SnpFilterResult. `regions` is suitable for primer3's SEQUENCE_EXCLUDED_REGION.
    """
    regions: list[list[int]] = []
    n_excluded = 0
    n_no_frequency = 0

    for rec in records:
        verdict = exceeds_maf_threshold(rec, threshold, source_indices, expected_sources)
        if verdict is None:
            # Policy: no frequency data means little evidence of a common polymorphism, so keep it.
            # Counted rather than logged per-variant to avoid noise in variant-dense regions.
            n_no_frequency += 1
            logger.debug("No MAF data for %s (class %s); position kept.", rec.get("name"), rec.get("class"))
            continue
        if not verdict:
            continue

        n_excluded += 1
        snp_start, snp_end = rec["chromStart"], rec["chromEnd"]
        # Zero-length variants (pure insertions): exclude the flanking base on each side.
        if snp_start == snp_end:
            snp_start, snp_end = snp_start - 1, snp_end + 1
        # Clip variants that straddle the edges of the template window.
        snp_start, snp_end = max(snp_start, win_start), min(snp_end, win_end)
        if snp_end > snp_start:
            regions.append([snp_start - win_start, snp_end - snp_start])

    return SnpFilterResult(
        regions=merge_regions(regions),
        n_variants=len(records),
        n_excluded=n_excluded,
        n_no_frequency=n_no_frequency,
    )


def add_excluded_regions(seq_tags: dict, regions: list[list[int]]) -> dict:
    """Combine SNP regions with any user-specified SEQUENCE_EXCLUDED_REGION.
    Returns a new dict (the input is not modified). If there is nothing to exclude,
    the tags are returned unchanged."""
    existing = seq_tags.get("SEQUENCE_EXCLUDED_REGION", [])
    # A single user region parses to a flat [start, length]; normalise to a list of lists.
    if existing and not isinstance(existing[0], (list, tuple)):
        existing = [existing]
    merged = merge_regions([*existing, *regions])
    return {**seq_tags, "SEQUENCE_EXCLUDED_REGION": merged} if merged else seq_tags

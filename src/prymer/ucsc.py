"""UCSC API access functions"""

import json
import requests

from prymer.exceptions import UCSCError


# --------------------------------------------------------------------------- #
# URL string construction
# --------------------------------------------------------------------------- #

def build_ucsc_url(genome: str, chrom: str, start: int, end: int) -> str:
    """Construct URL for UCSC API request."""
    return(f"https://api.genome.ucsc.edu/getData/sequence?"
           f"genome={genome};chrom={chrom};start={start};end={end}")

# SNP checking
def build_ucsc_track_url(genome: str, track: str, chrom: str, start: int, end: int) -> str:
    """Construct URL for UCSC track request."""
    return f"https://api.genome.ucsc.edu/getData/track?genome={genome};track={track};chrom={chrom};start={start};end={end}"

# --------------------------------------------------------------------------- #
# API calls
# --------------------------------------------------------------------------- #

def fetch_sequence(url: str, timeout: int = 10) -> str:
    """Fetch sequence from UCSC API. Returns string containing target sequence.
    Sequence strings are soft-masked for repeat regions (ATGatgctgAAA), enables use of primer3 PRIMER_LOWERCASE_MASKING=1."""
    try:
        response = requests.get(url, timeout=timeout)
        response.raise_for_status()
    except requests.RequestException as err:
        raise UCSCError(f"UCSC request failed: {err}\n {json.loads(err.response.text)["error"]}") from err
    return response.json()['dna']


def fetch_snps(url: str, track: str, timeout: int = 10) -> list[dict]:
    """Fetch variant records from UCSC track for given region."""
    try:
        response = requests.get(url, timeout=timeout)
        response.raise_for_status()
    except requests.RequestException as err:
        raise UCSCError(f"UCSC request failed: {err}") from err
    return response.json().get(track, [])

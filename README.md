# Prymer
Command line python programme to aid design of PCR primers, including around genomic fusion breakpoints.

# Details
The basic function of Prymer is to take a genomic coordinate, retrieve the genomic sequence context surrounding the coordinate from a UCSC genome (default = hg38),
and use this as a template for PCR primer design, such that the original coordinate is
contained in the PCR amplicon. If a larger target needs to be amplified, an additional coordinate can be specified to define a genomic range to be included in the amplicon (see example usage below).

Additionally, a pair of disperate genomic coordinates that represent the breakpoints of a genomic structural variant (SV) can be provided. In this case, the genomic sequence immediately up or downstream of each breakpoint is retrieved, sequences are then joined and primers are designed to amplify the genomic SV junction.

Prymer uses the prymer3-py wrapper of Primer3, and design parameters can be manually controlled using `--p3-sequence-tags` and/or `--p3-global-tags`, with options specified
by the [Primer3 v2.6.1. manual](https://htmlpreview.github.io/?https://github.com/primer3-org/primer3/blob/v2.6.1/src/primer3_manual.htm). A JSON file containing p3 parameters can be provided, an example of which is available in this repo.

If required, Prymer will assess the template sequence for SNPs contained in the dbSNP155 database, and primers will be designed to avoid SNPs above a give MAF threshold (default = 0.01) if possible. The source of the MAF value to check can be specified, as long as it is contained in the UCSC dbSNP155 data track. The template sequence is soft-masked for repetitive regions (as contained in the UCSC genome browser repeat mask track), so the Primer3 PRIMER_LOWERCASE_MASKING option can be set if required. SNP checking is not currently supported for SV design jobs.

The output is a csv file containing the details of the top (default n=5) primer pairs found by primer3. Prymer does not check for primer binding specificity, so primers should be checked with BLAT/BLAST before use if high specificity is required.

# Installation
### Prerequisites
- **Python 3.11** or newer
- **Internet connection.** Genomic data fetched from UCSC APIs at runtime

### Install
1. Clone the repo and move into it:
``` bash
git clone https://github.com/mvsalmon/prymer.git
cd prymer
```
2. Create virtual environment:
```bash
python3.11 -m venv .venv
```
3. Activate the venv:
  - Linux/macOS
    ```bash
    source .venv/bin/activate
    ```
    - Windows
    ```powershell
    .venv/Scripts/Activate.ps1
    ```
4. Install Prymer and dependencies:
```bash
pip install --upgrade pip
pip install .
```
5. Check the installation was successful:
```bash
prymer --help
```
To update, pull/clone the updated repository and run `pip install .`

# Example Usage
Single coordinate with default options:\
`prymer --start-coordinate chr1:10000`

Pair of coordinates representing a 100bp loci to be included in the amplicon:\
`prymer --start-coordinate chr1:10000 --end-cordinate chr1:10100`

Pair of coordinates representing genomic fusion breakpoints:\
`prymer --start-coordinate chr1:23456 --end-coordinate chr6:54321 --fusion-breakpoint --output-path path/to/output`

Single coordinate with SNP checking and Primer3 config file:
```
prymer --start-coordinate chr1:23456 \
  -output-name primer_design \
  --output-path path/to/output \
  --snp-check \
  --maf-threshold 0.005 \
  --maf-source GnomAD \
  --p3-config /path/to/config.json
```


# Full Usage Options
```
options:
      -h, --help            show this help message and exit
      -s START_COORDINATE, --start-coordinate START_COORDINATE
                            Genomic coordinate e.g "chr1:23,456" (quoted if it has commas). With --sv-breakpoint, this is the 5' breakpoint
      -e END_COORDINATE, --end-coordinate END_COORDINATE
                            Optional second genomic coordinate. Specifies the end of the PCR target range.When --sv-breakpoint is used, this is mandatory and specifies the 3' breakpoint location.
      -l TEMPLATE_SEQUENCE_LENGTH, --template-sequence-length TEMPLATE_SEQUENCE_LENGTH
                            Length of template sequence (in bp) around the target sequence in which primers will be designed.For SV, this is per-side of the breakpoint. Default: 500
      -r REFERENCE_GENOME, --reference-genome REFERENCE_GENOME
                            UCSC genome name. Default: hg38.
      -f, --sv-breakpoint   Design primers spanning an SV breakpoint. i.e. --start-cordinate and --end-cordinate are two regions that are normally non-contiguous
      -o OUTPUT_PATH, --output-path OUTPUT_PATH
                            Output filepath. Defaults: current directory
      -n OUTPUT_NAME, --output-name OUTPUT_NAME
                            Output file name (no extension). Default derived from coordinates
      --start-primer-position {5,3}
                            Specify the position of the primer relative to the breakpoint (5' or 3') for the --start_coordinate. Choose one of 5 or 3. Default 5. Note: do not include the trailing apostrophe.
      --end-primer-position {5,3}
                            As --start_primer_position, for --end_coordinate. Default 3.
      --reverse-complement {start,end,both}
                            Reverse complement the template sequence(s).
      --p3-global-tags [TAG=VALUE ...]
                            Specify additional primer3 global tags as a space separated list in the form "OPTION1_NAME=<value(s)>" "OPTION2_NAME=<value(s)>". The version of primer3 used is 2.6.1. See
                            https://htmlpreview.github.io/?https://github.com/primer3-org/primer3/blob/v2.6.1/src/primer3_manual.htm for details of all options available.
      --p3-sequence-tags [TAG=VALUE ...]
                            Specify additional primer3 sequence tags as a space separated list in the form "OPTION1_NAME=<value(s)>" "OPTION2_NAME=<value(s)>". The version of primer3 used is 2.6.1. See
                            https://htmlpreview.github.io/?https://github.com/primer3-org/primer3/blob/v2.6.1/src/primer3_manual.htm for details of all options available.
      --snp-check           If set, PCR template region will be checked for variants in the UCSC dbSNP155 track. Primers will not be placed over variants present in this track. Can be used with --maf-threshold and --maf-source to
                            control MAF cutoff thresholds and specific sources of MAF values. Only useable with human reference genomes.
      --maf-threshold MAF_THRESHOLD
                            If --snp-track is specified, SNPs in variant track with a MAF below this value will be ignored, and may be includedin the primer binding region. Must be used in conjunction with --snp-track. (default:
                            0.01).
      --maf-source SOURCE [SOURCE ...]
                            Define 1 or more sources for the dbSNP MAF value, as specified with --snp-maf-cutoff. If no source is given, a SNP will be excluded from primer regions if the MAF from any source is above the cutoff
                            level (default 0.01).Must be used in conjunction with --snp-check.
      --p3-config FILE      Path to JSON file containing preset primer3 global tag configuration options.Options given with --p3-global-tags will override those in the file. See p3_example_params.json for the required file
                            structure.
```



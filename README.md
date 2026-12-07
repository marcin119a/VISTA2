# VISTA: An integrated framework for structural variant discovery

VISTA is an integrated SV calling framework that leverages results of individual callers using a novel and robust filtering and merging algorithm.

## Installation

```shell
git clone https://github.com/marcin119a/VISTA2.git
cd VISTA2
pip install -e .
```

Requires Python 3.10+ and has no third-party runtime dependencies (`tomli` is installed on Python < 3.11).
The plotting helpers in `scripts/` need `pip install -e ".[analysis]"`.

## Usage

```shell
python -m vista -i [VCF ...] -s [human|mouse] -o [output folder]
```

Each input VCF belongs to one caller of the selected profile. Name the caller explicitly with
`CALLER=PATH`, or pass a bare path whose **file name** contains the caller name (case-insensitive).

## Examples

```shell
# bundled human profile (octopus, manta, delly, genomestrip), callers inferred from file names
python -m vista -s human -o results -i manta_HG002.vcf delly_HG002.vcf genomestrip_HG002.vcf octopus_HG002.vcf

# same, naming the callers explicitly
python -m vista -s human -o results -i manta=a.vcf delly=b.vcf genomestrip=c.vcf octopus=d.vcf

# your own callers, described in a profile file
python -m vista --profile my_profile.toml -o results -i gridss=a.vcf sniffles=b.vcf

# label calls against a gold standard and write summary.txt
python -m vista -s human -o results -i ... -g gold.vcf -a -t 100
```

## Command-line options

- `-h, --help`: Show the help message and exit.
- `-i, --inputs`: Input VCF files, as `CALLER=PATH` or bare paths.
- `-s, --sample`: Use a bundled profile: `human` or `mouse`.
- `--profile`: Use a custom profile TOML file instead of `-s`.
- `-o, --output`: Output folder (created if missing).
- `-g, --gold`: Gold standard VCF.
- `-a, --analysis`: Label calls TP/FP against the gold standard and report statistics (needs `-g` and `-t`).
- `-t, --threshold`: Position tolerance for the comparison (exclusive).

Outputs: `VISTA.vcf` (merged calls), and with `-a` also `modified_VISTA_<threshold>.vcf` (calls flagged
`FLAG=TP`/`FLAG=FP`) and `summary.txt` (F-score, precision, sensitivity).

## Profiles

A profile says which callers VISTA merges and which SV length (`SVLEN`) range each one contributes.
Swapping a tool, or adding one, is a change to a TOML file, not to the code. The bundled profiles live in
[`vista/profiles/`](vista/profiles).

```toml
name = "custom"
chromosomes = [1, 2, "X"]        # optional, used by the TP/FP comparison; default 1-22

[[callers]]
name = "gridss"                  # the CALLER in CALLER=PATH
min_svlen = 50                   # inclusive
max_svlen = 500                  # exclusive; omit for an open-ended range
svlen_field = "SVLEN"            # optional: INFO key holding the length
abs_svlen = true                 # optional: take |SVLEN| (many callers report deletions as negative)

[[callers]]
name = "sniffles"
min_svlen = 500
```

Profiles are validated when loaded: caller names must be unique, `max_svlen` must exceed `min_svlen`, ranges
must not overlap, and unknown keys are rejected rather than silently ignored.

## Differences from the pre-profile versions

- The tool is run as `python -m vista` (there is no `vista.py` any more) and works from any directory.
- A length exactly on a range boundary (100, 500, 1000 in the bundled profiles) is taken from **one** caller.
  Previously both neighbouring callers contributed it, so the record appeared twice in `VISTA.vcf` and
  sensitivity could exceed 1.
- INFO fields are read by name (`SVLEN`, `END`) instead of by position, and the compared VCF is tab-separated.
- `PyVCF` is no longer required, and a run with no calls reports 0.0 instead of crashing.

## Development

```shell
pip install -e ".[test]"
pytest --cov
ruff check vista tests && black --check vista tests
```

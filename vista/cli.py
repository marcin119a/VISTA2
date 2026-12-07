"""Command-line interface: python -m vista."""

from __future__ import annotations

import argparse
from collections.abc import Sequence

from vista.config import bundled_profile_names, load_profile
from vista.pipeline import resolve_inputs, run

DESCRIPTION = """\
Merge structural-variant VCFs from several callers into one, using a profile that says
which caller contributes which SVLEN range.

examples:
  python -m vista -s human -o results -i manta_HG002.vcf delly_HG002.vcf \\
      genomestrip_HG002.vcf octopus_HG002.vcf
  python -m vista --profile my_profile.toml -o results -i gridss=a.vcf sniffles=b.vcf
"""


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m vista",
        description=DESCRIPTION,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-i",
        "--inputs",
        nargs="+",
        required=True,
        metavar="VCF",
        help="input VCFs, as CALLER=PATH or bare paths whose file name contains the caller name",
    )
    profile = parser.add_mutually_exclusive_group(required=True)
    profile.add_argument(
        "-s",
        "--sample",
        choices=bundled_profile_names(),
        help="use a bundled profile",
    )
    profile.add_argument("--profile", help="path to a profile TOML file")
    parser.add_argument("-o", "--output", required=True, help="output folder")
    parser.add_argument("-g", "--gold", help="gold standard VCF")
    parser.add_argument(
        "-a", "--analysis", action="store_true", help="label calls and report statistics"
    )
    parser.add_argument("-t", "--threshold", type=int, help="position tolerance for comparison")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.analysis and (args.gold is None or args.threshold is None):
        parser.error("--analysis requires --gold and --threshold")
    try:
        profile = load_profile(args.profile or args.sample)
        inputs = resolve_inputs(args.inputs, profile)
        run(inputs, profile, args.output, args.analysis, args.gold, args.threshold)
    except (ValueError, OSError) as exc:  # ConfigError and VcfError are ValueErrors
        parser.error(str(exc))
    return 0

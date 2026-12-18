"""
CLI to add or update FITS header keywords in-place.

Examples:
    fits_header "*.fits" FILTER=L RANK=5
    fits_header "**/*.fits.gz" OBSERVER=Pascal PI="John Doe"
"""

import argparse
import glob
from pathlib import Path

from astropy.io import fits


def _expand_inputs(patterns: list[str]) -> list:
    """Expand shell-style patterns and keep each input only once."""
    files = dict.fromkeys(
        Path(match)
        for pattern in patterns
        for match in glob.glob(pattern, recursive=True)
    )
    return sorted(files)


def _parse_value(value: str):
    """Convert string value to FITS-compatible type."""
    lower = value.lower()

    if lower == "true":
        return True

    if lower == "false":
        return False

    try:
        return int(value)
    except ValueError:
        pass

    try:
        return float(value)
    except ValueError:
        pass

    return value


def _parse_keyword(keyword_arg: str) -> tuple[str, object]:
    """Parse KEY=VALUE expression."""
    if "=" not in keyword_arg:
        raise ValueError(
            f"invalid keyword specification '{keyword_arg}', expected KEY=VALUE"
        )

    key, value = keyword_arg.split("=", 1)

    key = key.strip().upper()

    if not key:
        raise ValueError(f"invalid keyword specification '{keyword_arg}'")

    return key, _parse_value(value.strip())


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Add or update FITS header keywords in-place."
    )

    parser.add_argument(
        "inputs",
        nargs="+",
        help="FITS file paths or wildcard patterns",
    )

    parser.add_argument(
        "--set",
        dest="keywords",
        nargs="+",
        required=True,
        metavar="KEY=VALUE",
        help="header keyword assignments",
    )

    args = parser.parse_args(argv)

    files = _expand_inputs(args.inputs)

    if not files:
        parser.error("no input files matched")

    try:
        assignments = dict(
            _parse_keyword(item)
            for item in args.keywords
        )
    except ValueError as error:
        parser.error(str(error))

    for source in files:
        try:
            with fits.open(source, mode="update") as hdul:
                hdr = hdul[0].header

                for key, value in assignments.items():
                    hdr[key] = value

                hdul.flush()

            print(
                f"{source}: "
                + ", ".join(f"{k}={v}" for k, v in assignments.items())
            )

        except Exception as error:
            parser.error(f"{source}: {error}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())


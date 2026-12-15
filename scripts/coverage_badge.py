"""Publish measured branch-aware coverage in the job summary and README badge."""

from __future__ import annotations

import argparse
import json
import logging
import math
import os
from collections.abc import Sequence
from pathlib import Path

LOGGER = logging.getLogger(__name__)


def main(*, argv: Sequence[str] | None = None) -> int:
    """Write a badge from Coverage.py totals, without uploading test data.

    Args:
        argv: Named options for the JSON report and optional local SVG destination.

    Returns:
        Zero when coverage exceeds 95%, one for insufficient coverage and two for
        an invalid input file or failed write.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--badge", type=Path)
    options = parser.parse_args(argv)
    try:
        totals = json.loads(options.report.read_text(encoding="utf-8"))["totals"]
        statements = int(totals["num_statements"])
        branches = int(totals["num_branches"])
        lines = int(totals["covered_lines"])
        taken = int(totals["covered_branches"])
        if not (0 <= lines <= statements and 0 <= taken <= branches and statements and branches):
            raise ValueError("A non-empty report with branch measurement is required.")
        score = 100 * (lines + taken) / (statements + branches)
        if not math.isclose(score, float(totals["percent_covered"])):
            raise ValueError("Coverage totals disagree.")
        passing = score >= 95.01
        message = (
            f"**Coverage: {score:.2f}%** (required ≥95.01%) · "
            f"{lines}/{statements} statements · {taken}/{branches} branch outcomes"
        )
        print(message)
        if summary := os.environ.get("GITHUB_STEP_SUMMARY"):
            with Path(summary).open("a", encoding="utf-8") as handle:
                print(message, file=handle)
        if options.badge:
            colour = "#16774a" if passing else "#a62024"
            options.badge.write_text(
                f'<svg xmlns="http://www.w3.org/2000/svg" width="149" height="20" '
                f'role="img" aria-label="Coverage: {score:.2f}%">\n'
                f'  <title>Coverage: {score:.2f}%</title>\n'
                '  <rect width="149" height="20" rx="3" fill="#344454"/>\n'
                f'  <path fill="{colour}" d="M88 0h58q3 0 3 3v14q0 3-3 3H88z"/>\n'
                '  <g fill="white" font-family="Verdana,sans-serif" font-size="11" '
                'text-anchor="middle">\n'
                '    <text x="44" y="14">test coverage</text>\n'
                f'    <text x="118" y="14">{score:.2f}%</text>\n'
                '  </g>\n</svg>\n',
                encoding="utf-8",
            )
        return 0 if passing else 1
    except (OSError, ValueError, TypeError, KeyError) as error:
        LOGGER.error("Could not publish coverage: %s", error)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())

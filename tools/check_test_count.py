#!/usr/bin/env python
"""Guard the test counts the repository's documents claim.

``README.md``, ``results.md`` and ``docs/RESULTS.md`` (Table 6) quote the
size of the test suite as a headline number. Nothing checked that number
against the suite, so a quoted count could drift away from the code
without anything noticing.

This tool collects the suite with ``pytest --collect-only`` and compares the
collected count with the counts the live documents quote. A count claim is
the sum of its passed, failed and skipped components, so it is compared with
the *collected* count, which does not depend on whether the optional
``anndata`` extra is installed.

Dated rows of past runs in the ``docs/RESULTS.md`` validation log are
historical records, not current claims: they are exempt from the comparison,
and every exemption is printed on every run so that an exemption is never
silent.

Exit codes:
    0 -- every current count claim matches the collected count.
    1 -- a current count claim does not match the collected count.
    2 -- the collected count could not be determined (fail closed).
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

DEFAULT_ROOT = Path(__file__).resolve().parents[1]

#: The current claim in ``README.md``: one line of passed/failed/skipped.
_README_CLAIM = re.compile(
    r"Suite:\s*(?P<passed>\d+)\s+passed,\s*(?P<failed>\d+)\s+failed,"
    r"\s*(?P<skipped>\d+)\s+skipped"
)

#: A row of the ``docs/RESULTS.md`` Table 6 validation log.
_RESULTS_ROW = re.compile(
    r"^\|\s*(?P<branch>[^|]+?)\s*\|\s*(?P<passed>\d+)\s*\|\s*(?P<failed>\d+)\s*"
    r"\|\s*(?P<skipped>\d+)\s*\|",
    re.MULTILINE,
)

#: A dated branch label, e.g. ``main (2026-12-08)``.
_DATED_BRANCH = re.compile(r"^main\s*\((?P<date>\d{4}-\d{2}-\d{2})\)$")

#: The rows of the ``results.md`` verification table that make up a count.
_RESULTS_MD_ROWS = ("Tests passed", "Tests failed", "Errors", "Skipped")


@dataclass(frozen=True)
class Claim:
    """One test-count claim made by a document.

    Attributes:
        document: Document that makes the claim, relative to the root.
        location: Human-readable place of the claim inside the document.
        total: Sum of the claimed passed, failed and skipped counts.
        text: The raw line the claim was read from.
        date: Date of the validation run, for a dated claim, or None.
    """

    document: str
    location: str
    total: int
    text: str
    date: str | None = None

    def describe(self) -> str:
        """Return a one-line description of the claim."""
        suffix = f" ({self.date})" if self.date else ""
        return f"{self.document}: {self.location}{suffix} claims {self.total}"


def collect_test_count(root: Path) -> int | None:
    """Return the number of tests pytest collects, or None if unknown.

    The suite is collected in a child process so that the count is the one
    the test runner itself reports, never a number parsed out of prose. If
    the collection fails, or its summary line cannot be read, None is
    returned and the caller fails closed.

    Args:
        root: Repository root to collect from.

    Returns:
        The number of collected tests, or None if it could not be determined.
    """
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(
        [str(root), str(root / "src"), env.get("PYTHONPATH", "")]
    )
    process = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "--collect-only"],
        cwd=root,
        env=env,
        capture_output=True,
        check=False,
        text=True,
    )
    match = re.search(r"(\d+) tests? collected", process.stdout)
    if process.returncode != 0 or match is None:
        return None
    return int(match.group(1))


def readme_claim(text: str) -> Claim | None:
    """Return the count claim of ``README.md``, or None if it states none.

    Args:
        text: The text of ``README.md``.

    Returns:
        The claim, or None when the document states no count.
    """
    match = _README_CLAIM.search(text)
    if match is None:
        return None
    total = sum(int(match.group(name)) for name in ("passed", "failed", "skipped"))
    return Claim(
        document="README.md",
        location="the Validation row of the results table",
        total=total,
        text=match.group(0),
    )


def results_md_claim(text: str) -> Claim | None:
    """Return the count claim of the ``results.md`` verification table.

    Args:
        text: The text of ``results.md``.

    Returns:
        The claim, or None when the table does not state every component.
    """
    values: dict[str, int] = {}
    for label in _RESULTS_MD_ROWS:
        pattern = re.compile(
            rf"^\|\s*{re.escape(label)}\s*\|\s*\**(\d+)\**\s*\|", re.MULTILINE
        )
        match = pattern.search(text)
        if match is None:
            return None
        values[label] = int(match.group(1))
    total = sum(values.values())
    return Claim(
        document="results.md",
        location="the verification run table",
        total=total,
        text=" | ".join(f"{label}={value}" for label, value in values.items()),
    )


def results_md_log(text: str) -> list[Claim]:
    """Return the rows of the ``docs/RESULTS.md`` Table 6 validation log.

    Args:
        text: The text of ``docs/RESULTS.md``.

    Returns:
        One claim per validation-log row, in document order.
    """
    marker = text.find("**Table 6.")
    if marker < 0:
        return []
    claims: list[Claim] = []
    for match in _RESULTS_ROW.finditer(text[marker:]):
        branch = match.group("branch").strip()
        total = sum(
            int(match.group(name)) for name in ("passed", "failed", "skipped")
        )
        dated = _DATED_BRANCH.match(branch)
        claims.append(
            Claim(
                document="docs/RESULTS.md",
                location=f"the Table 6 row for {branch}",
                total=total,
                text=match.group(0).strip(),
                date=dated.group("date") if dated else None,
            )
        )
    return claims


def evaluate(root: Path, collected: int) -> tuple[list[str], list[str]]:
    """Compare the collected test count with the counts the documents claim.

    Args:
        root: Repository root holding the documents.
        collected: The number of tests the suite collects.

    Returns:
        A tuple ``(failures, exemptions)``. Each failure is a message for a
        claim that does not match the collected count, or for a document that
        should carry a claim and does not. Each exemption is a message for a
        historical claim that was not compared.
    """
    failures: list[str] = []
    exemptions: list[str] = []

    readme = root / "README.md"
    if not readme.exists():
        failures.append("README.md is missing")
    else:
        claim = readme_claim(readme.read_text(encoding="utf-8"))
        if claim is None:
            failures.append("README.md states no test count")
        elif claim.total != collected:
            failures.append(f"{claim.describe()}, but the suite collects {collected}")

    verification = root / "results.md"
    if not verification.exists():
        failures.append("results.md is missing")
    else:
        claim = results_md_claim(verification.read_text(encoding="utf-8"))
        if claim is None:
            failures.append("results.md states no complete test count")
        elif claim.total != collected:
            failures.append(f"{claim.describe()}, but the suite collects {collected}")

    results_doc = root / "docs" / "RESULTS.md"
    if not results_doc.exists():
        failures.append("docs/RESULTS.md is missing")
    else:
        claims = results_md_log(results_doc.read_text(encoding="utf-8"))
        dated = [claim for claim in claims if claim.date is not None]
        if not dated:
            failures.append("docs/RESULTS.md Table 6 states no dated validation row")
        else:
            newest = max(claim.date for claim in dated)
            for claim in dated:
                if claim.date == newest:
                    if claim.total != collected:
                        failures.append(
                            f"{claim.describe()}, but the suite collects {collected}"
                        )
                else:
                    exemptions.append(f"historical run, not compared: {claim.describe()}")
        for claim in claims:
            if claim.date is None:
                exemptions.append(f"branch record, not compared: {claim.describe()}")

    return failures, exemptions


def main(argv: list[str] | None = None) -> int:
    """Run the guard.

    Args:
        argv: Optional argument list (defaults to ``sys.argv[1:]``).

    Returns:
        0 when every current count claim matches, 1 when one does not, and
        2 when the collected count could not be determined.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--root",
        type=Path,
        default=DEFAULT_ROOT,
        help="repository root holding the documents and the suite",
    )
    args = parser.parse_args(argv)

    collected = collect_test_count(args.root)
    if collected is None:
        print(
            "could not determine the collected test count; failing closed",
            file=sys.stderr,
        )
        return 2

    failures, exemptions = evaluate(args.root, collected)
    for exemption in exemptions:
        print(f"exempt: {exemption}")
    if failures:
        for failure in failures:
            print(f"FAIL: {failure}", file=sys.stderr)
        return 1
    print(f"OK: every current count claim matches the suite ({collected} tests)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

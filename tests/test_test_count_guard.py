"""Tests for the documented-test-count guard.

The guard is only worth having if it can fail, so these tests give it a
document that quotes a wrong count and require it to be rejected, and they
run the guard end to end over a temporary repository root.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))

from check_test_count import (
    collect_test_count,
    evaluate,
    main,
    readme_claim,
    results_md_claim,
    results_md_log,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


def _write_documents(root: Path, total: int) -> None:
    """Write a minimal set of documents that quote ``total`` tests.

    Args:
        root: Directory to write the documents into.
        total: The test count the documents claim.
    """
    (root / "docs").mkdir(parents=True, exist_ok=True)
    (root / "README.md").write_text(
        "| Validation | "
        f"Suite: {total} passed, 0 failed, 0 skipped (with the optional "
        "h5ad reader installed) | RESULTS.md Table 6 |\n",
        encoding="utf-8",
    )
    (root / "results.md").write_text(
        "| Metric | Value |\n"
        "|---|---|\n"
        f"| Tests passed | **{total}** |\n"
        "| Tests failed | 0 |\n"
        "| Errors | 0 |\n"
        "| Skipped | 0 |\n",
        encoding="utf-8",
    )
    (root / "docs" / "RESULTS.md").write_text(
        "**Table 6. Computational validation of the analysis codebase "
        "(completed).**\n\n"
        "| Branch | Tests passed | Failed | Skipped | Wall clock | Environment |\n"
        "|---|---|---|---|---|---|\n"
        f"| main (2026-01-01) | {total} | 0 | 0 | 1.00 s | Python 3.12 |\n"
        f"| main (2026-01-02) | {total} | 0 | 0 | 1.00 s | Python 3.12 |\n",
        encoding="utf-8",
    )


def _write_sample_suite(root: Path, n_tests: int) -> None:
    """Write a throwaway suite with ``n_tests`` tests.

    Args:
        root: Directory to write the suite into.
        n_tests: Number of tests to write.
    """
    tests = root / "tests"
    tests.mkdir(parents=True, exist_ok=True)
    body = "\n\n".join(
        f"def test_sample_{index}():\n    assert True\n" for index in range(n_tests)
    )
    (tests / "test_sample.py").write_text(body, encoding="utf-8")


def test_readme_claim_sums_the_count_components():
    """The README claim is the sum of its passed, failed and skipped parts."""
    text = "| Validation | Suite: 12 passed, 1 failed, 2 skipped | Table 6 |\n"
    claim = readme_claim(text)
    assert claim is not None
    assert claim.total == 15


def test_results_md_claim_requires_every_component():
    """An incomplete verification table is not read as a count claim."""
    assert results_md_claim("| Tests passed | **12** |\n") is None
    text = (
        "| Tests passed | **12** |\n"
        "| Tests failed | 0 |\n"
        "| Errors | 0 |\n"
        "| Skipped | 1 |\n"
    )
    claim = results_md_claim(text)
    assert claim is not None
    assert claim.total == 13


def test_results_md_log_keeps_earlier_rows_as_historical():
    """Only the newest dated validation row is a current claim."""
    text = (
        "**Table 6. Computational validation.**\n\n"
        "| Branch | Tests passed | Failed | Skipped | Wall clock | Environment |\n"
        "|---|---|---|---|---|---|\n"
        "| main (2026-01-01) | 32 | 0 | 0 | 1.73 s | Python 3.12 |\n"
        "| main (2026-01-02) | 54 | 0 | 0 | 1.69 s | Python 3.12 |\n"
        "| mavis/verify-and-reproduce | 18 | 0 | 1 | 5.52 s | Python 3.11 |\n"
    )
    claims = results_md_log(text)
    assert len(claims) == 3
    dated = [claim for claim in claims if claim.date is not None]
    assert max(claim.date for claim in dated) == "2026-01-02"


def test_guard_rejects_a_document_that_quotes_a_wrong_count(tmp_path):
    """A wrong count in any current claim is a failure, not a pass."""
    _write_documents(tmp_path, total=99)
    failures, _ = evaluate(tmp_path, collected=42)
    assert len(failures) == 3
    assert any("README.md" in failure for failure in failures)
    assert any("results.md" in failure for failure in failures)
    assert any("docs/RESULTS.md" in failure for failure in failures)


def test_guard_accepts_documents_that_quote_the_collected_count(tmp_path):
    """Matching counts pass, and the older dated rows are exempt."""
    _write_documents(tmp_path, total=42)
    failures, exemptions = evaluate(tmp_path, collected=42)
    assert failures == []
    assert len(exemptions) == 1
    assert "2026-01-01" in exemptions[0]


def test_guard_reports_a_document_that_states_no_count(tmp_path):
    """A document that drops its count is a failure, not a silent pass."""
    _write_documents(tmp_path, total=42)
    (tmp_path / "README.md").write_text("No count here.\n", encoding="utf-8")
    failures, _ = evaluate(tmp_path, collected=42)
    assert any("README.md states no test count" in failure for failure in failures)


def test_guard_collects_the_suite_of_the_repository():
    """The collected count of this repository is the number pytest reports."""
    collected = collect_test_count(REPO_ROOT)
    assert collected is not None
    assert collected > 0


def test_guard_fails_end_to_end_on_a_wrong_count(tmp_path):
    """The command exits 1 over a repository whose documents are wrong."""
    _write_documents(tmp_path, total=99)
    _write_sample_suite(tmp_path, n_tests=2)
    assert main(["--root", str(tmp_path)]) == 1


def test_guard_succeeds_end_to_end_on_a_matching_count(tmp_path):
    """The command exits 0 over a repository whose documents are right."""
    _write_sample_suite(tmp_path, n_tests=2)
    _write_documents(tmp_path, total=2)
    assert main(["--root", str(tmp_path)]) == 0


def test_guard_fails_closed_when_the_suite_cannot_be_collected(tmp_path):
    """An unreadable collection exits 2, never 0."""
    assert collect_test_count(tmp_path) is None
    assert main(["--root", str(tmp_path)]) == 2


def test_guard_runs_as_a_script(tmp_path):
    """The tool is runnable from the command line."""
    _write_sample_suite(tmp_path, n_tests=1)
    _write_documents(tmp_path, total=1)
    process = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "tools" / "check_test_count.py"),
            "--root",
            str(tmp_path),
        ],
        capture_output=True,
        check=False,
        text=True,
    )
    assert process.returncode == 0, process.stdout + process.stderr
    assert "OK:" in process.stdout

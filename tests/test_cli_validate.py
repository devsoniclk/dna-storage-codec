"""Tests for the exit status of the validate command."""

from click.testing import CliRunner

from dna_storage_codec.cli import cli

# Balanced GC, no homopolymer over 3 and no hairpin: passes the default screen.
COMPLIANT = "ACACGACGCTCTTCCGATCT"
# A run of eight A bases breaks the default homopolymer limit of 3.
NON_COMPLIANT = "ACGTAAAAAAAAGCGC"


def test_validate_reports_without_failing_by_default() -> None:
    runner = CliRunner()
    res = runner.invoke(cli, ["validate", "-s", NON_COMPLIANT])
    assert res.exit_code == 0
    assert "Homopolymer" in res.output


def test_validate_strict_fails_on_violations() -> None:
    """--strict lets scripts and CI gate on a pool that would not synthesize cleanly."""
    runner = CliRunner()
    res = runner.invoke(cli, ["validate", "--strict", "-s", NON_COMPLIANT])
    assert res.exit_code == 1
    assert "Pass Rate" in res.output


def test_validate_strict_passes_compliant_input() -> None:
    runner = CliRunner()
    res = runner.invoke(cli, ["validate", "--strict", "-s", COMPLIANT])
    assert res.exit_code == 0, res.output

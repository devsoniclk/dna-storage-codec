"""Tests for the exit status of the validate command."""

import pytest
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


@pytest.mark.parametrize(
    "content",
    ["", ">oligo_00000_seed_1_K_3\n", '{"metadata": {}, "oligos": []}'],
)
def test_validate_fails_when_input_has_no_sequences(tmp_path, content) -> None:
    """An empty or truncated pool must not pass a --strict gate as 0 of 0 compliant."""
    path = tmp_path / "pool.fasta"
    path.write_text(content, encoding="utf-8")
    for extra in ([], ["--strict"]):
        res = CliRunner().invoke(cli, ["validate", *extra, "-i", str(path)])
        assert res.exit_code == 1, res.output
        assert "No DNA sequences found" in res.output


def test_validate_strict_fails_on_non_nucleotide_characters() -> None:
    res = CliRunner().invoke(cli, ["validate", "--strict", "-s", "ACGTGCATXCGATGCAJCGTAGC"])
    assert res.exit_code == 1
    assert "Non-nucleotide characters: 'J', 'X'" in res.output


@pytest.mark.parametrize(
    ("extra", "option"),
    [
        (["--min-gc", "70", "--max-gc", "30"], "--min-gc"),
        (["--min-gc", "nan"], "--min-gc"),
        (["--max-gc", "120"], "--max-gc"),
        (["--max-homopolymer", "0"], "--max-homopolymer"),
    ],
)
def test_validate_rejects_constraints_no_sequence_can_meet(extra, option) -> None:
    """Swapped or impossible bounds used to fail every oligo, and a NaN bound passed
    every one, instead of pointing at the mistyped option."""
    res = CliRunner().invoke(cli, ["validate", "--strict", "-s", COMPLIANT, *extra])
    assert res.exit_code == 2, res.output
    assert option in res.output
    assert "Pass Rate" not in res.output

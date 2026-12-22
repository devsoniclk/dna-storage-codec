"""Channel error rates are probabilities and must lie between 0 and 1."""

import pytest
from click.testing import CliRunner

from dna_storage_codec.channel import NoisyChannelSimulator
from dna_storage_codec.cli import cli


@pytest.mark.parametrize(
    "kwargs",
    [
        {"p_sub": -0.01},
        {"p_ins": 1.5},
        {"p_del": float("nan")},
        {"p_drop": 15.0},
        # Deletion and substitution share one draw per base, so together they
        # cannot exceed certainty.
        {"p_sub": 0.7, "p_del": 0.5},
    ],
)
def test_simulator_rejects_rates_that_are_not_probabilities(kwargs: dict) -> None:
    with pytest.raises(ValueError):
        NoisyChannelSimulator(**kwargs)


def test_simulator_accepts_boundary_rates() -> None:
    sim = NoisyChannelSimulator(p_sub=1.0, p_ins=0.0, p_del=0.0, p_drop=1.0)
    assert sim.simulate([]) == []


def test_simulate_cli_reports_rate_given_as_a_percentage(tmp_path) -> None:
    """--p-drop 15 meant as 15 percent used to drop every oligo without a word."""
    pool = tmp_path / "pool.fasta"
    pool.write_text(">oligo_00000_seed_1_K_1\nACGTACGTACGT\n", encoding="utf-8")
    res = CliRunner().invoke(
        cli, ["simulate", "-i", str(pool), "-o", str(tmp_path / "r.fasta"), "--p-drop", "15"]
    )
    assert res.exit_code == 2
    assert "--p-drop" in res.output
    assert not (tmp_path / "r.fasta").exists()

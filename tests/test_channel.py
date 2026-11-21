"""Tests for stochastic physical DNA synthesis and sequencing channel simulator."""

from dna_storage_codec.channel import NoisyChannelSimulator
from dna_storage_codec.oligo import Oligo


def test_channel_simulator_degrade_sequence() -> None:
    """Validate substitution and indel operations in noisy channel simulator."""
    sim = NoisyChannelSimulator(p_sub=0.1, p_ins=0.05, p_del=0.05, p_drop=0.0, seed=123)
    seq = "ACGT" * 25
    degraded = sim.degrade_sequence(seq)
    assert isinstance(degraded, str)
    assert len(degraded) > 0
    # With 10% sub rate and indels, degraded should differ from clean sequence
    assert degraded != seq


def test_channel_simulator_pool_dropout() -> None:
    """Validate dropout rate removes proportion of oligos."""
    oligos = [
        Oligo(seed=i, payload_bytes=b"dummy", parity_bytes=b"par", sequence="ACGT" * 10)
        for i in range(100)
    ]

    sim = NoisyChannelSimulator(p_sub=0.0, p_ins=0.0, p_del=0.0, p_drop=0.20, seed=42)
    reads = sim.simulate(oligos)
    # With 20% dropout on 100 oligos, should receive roughly 70-90 reads
    assert len(reads) < 100
    assert len(reads) > 60

"""Stochastic physical channel simulation for DNA synthesis and sequencing degradation."""

import random

from dna_storage_codec.oligo import Oligo

BASES = ["A", "C", "G", "T"]


class NoisyChannelSimulator:
    """Simulates physical degradation across synthesis, PCR amplification, and sequencing."""

    def __init__(
        self,
        p_sub: float = 0.005,
        p_ins: float = 0.001,
        p_del: float = 0.001,
        p_drop: float = 0.05,
        seed: int = 42,
    ) -> None:
        rates = {"p_sub": p_sub, "p_ins": p_ins, "p_del": p_del, "p_drop": p_drop}
        for name, rate in rates.items():
            if not 0.0 <= rate <= 1.0:
                raise ValueError(f"{name} must be a probability between 0 and 1, got {rate}")
        if p_sub + p_del > 1.0:
            # Each base takes one draw that decides deletion, then substitution.
            raise ValueError(f"p_sub + p_del must not exceed 1, got {p_sub + p_del}")
        self.p_sub = p_sub
        self.p_ins = p_ins
        self.p_del = p_del
        self.p_drop = p_drop
        self.prng = random.Random(seed)

    def degrade_sequence(self, seq: str) -> str:
        """Apply substitution, insertion, and deletion noise to a single DNA sequence."""
        res = []
        for base in seq:
            r = self.prng.random()
            # Deletion check
            if r < self.p_del:
                continue

            # Substitution check
            if r < self.p_del + self.p_sub:
                alt = [b for b in BASES if b != base]
                res.append(self.prng.choice(alt))
            else:
                res.append(base)

            # Insertion check
            if self.prng.random() < self.p_ins:
                res.append(self.prng.choice(BASES))

        return "".join(res)

    def simulate(self, oligos: list[Oligo]) -> list[str]:
        """Simulate channel passage for an entire oligo pool with dropouts."""
        sequenced_reads = []
        for oligo in oligos:
            if self.prng.random() < self.p_drop:
                # Oligo lost due to synthesis dropout or PCR failure
                continue
            degraded = self.degrade_sequence(oligo.sequence)
            sequenced_reads.append(degraded)
        return sequenced_reads

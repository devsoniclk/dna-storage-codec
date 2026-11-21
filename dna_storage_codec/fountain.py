"""Luby Transform (LT) DNA fountain codes with Robust Soliton degree distributions."""

from __future__ import annotations

import math
import random
from dataclasses import dataclass


@dataclass
class Droplet:
    """A rateless droplet packet produced by the fountain encoder."""

    seed: int
    degree: int
    chunk_indices: list[int]
    payload: bytes
    total_chunks: int = 0


class RobustSolitonDistribution:
    """Robust Soliton distribution for LT codes."""

    def __init__(self, K: int, c: float = 0.05, delta: float = 0.05) -> None:
        self.K = max(1, K)
        self.c = c
        self.delta = delta

        # Ideal Soliton distribution rho(d)
        rho = [0.0] * (self.K + 1)
        rho[1] = 1.0 / self.K
        for d in range(2, self.K + 1):
            rho[d] = 1.0 / (d * (d - 1))

        # Robust component tau(d)
        tau = [0.0] * (self.K + 1)
        R = c * math.log(self.K / delta) * math.sqrt(self.K)
        pivot = max(1, min(self.K, math.floor(self.K / R))) if R > 0 else 1

        for d in range(1, pivot):
            tau[d] = R / (d * self.K)
        if pivot <= self.K and R > 0:
            tau[pivot] = (R * math.log(R / delta)) / self.K

        # Combined normalized distribution mu(d)
        total = sum(rho[d] + tau[d] for d in range(1, self.K + 1))
        self.probabilities = [(rho[d] + tau[d]) / total for d in range(1, self.K + 1)]

        # Cumulative distribution function
        self.cdf = []
        cumulative = 0.0
        for p in self.probabilities:
            cumulative += p
            self.cdf.append(cumulative)
        self.cdf[-1] = 1.0

    def sample_degree(self, prng: random.Random) -> int:
        """Sample degree d from the distribution using the given PRNG."""
        u = prng.random()
        for idx, threshold in enumerate(self.cdf):
            if u <= threshold:
                return idx + 1
        return self.K


class FountainEncoder:
    """Rateless DNA fountain encoder producing packets from chunked source data."""

    def __init__(self, chunks: list[bytes], c: float = 0.05, delta: float = 0.05) -> None:
        if not chunks:
            raise ValueError("Chunks list cannot be empty")
        self.chunks = chunks
        self.K = len(chunks)
        self.chunk_size = len(chunks[0])
        for c_idx, ch in enumerate(chunks):
            if len(ch) != self.chunk_size:
                raise ValueError(
                    f"Chunk {c_idx} has mismatched length {len(ch)} != {self.chunk_size}"
                )
        self.distribution = RobustSolitonDistribution(self.K, c=c, delta=delta)

    def generate_droplet(self, seed: int) -> Droplet:
        """Deterministically generate a droplet from a 32-bit seed."""
        prng = random.Random(seed)
        degree = self.distribution.sample_degree(prng)
        # Select 'degree' distinct indices from 0..K-1
        chunk_indices = sorted(prng.sample(range(self.K), degree))

        # XOR payload combination
        payload = bytearray(self.chunk_size)
        for idx in chunk_indices:
            chunk = self.chunks[idx]
            for b in range(self.chunk_size):
                payload[b] ^= chunk[b]

        return Droplet(
            seed=seed,
            degree=degree,
            chunk_indices=chunk_indices,
            payload=bytes(payload),
            total_chunks=self.K,
        )


class FountainDecoder:
    """Iterative belief-propagation peeling decoder with GF(2) elimination fallback for LT codes."""

    def __init__(self, K: int, chunk_size: int, c: float = 0.05, delta: float = 0.05) -> None:
        self.K = max(1, K)
        self.chunk_size = chunk_size
        self.distribution = RobustSolitonDistribution(self.K, c=c, delta=delta)
        self.resolved_chunks: dict[int, bytes] = {}
        # Unresolved droplets: id -> (set(unresolved_chunk_indices), bytearray_payload)
        self.droplets: dict[int, tuple[set[int], bytearray]] = {}
        # Mapping from chunk_idx -> set of droplet_ids depending on it
        self.chunk_to_droplets: dict[int, set[int]] = {i: set() for i in range(self.K)}
        self.seen_seeds: set[int] = set()
        self.all_droplets: list[tuple[int, bytes]] = []
        self.droplet_counter = 0

    @property
    def is_complete(self) -> bool:
        """Returns True when all K source chunks have been resolved."""
        if len(self.resolved_chunks) == self.K:
            return True
        if len(self.seen_seeds) >= self.K:
            self._gaussian_elimination()
        return len(self.resolved_chunks) == self.K

    @property
    def progress(self) -> float:
        """Fraction of source chunks recovered (0.0 to 1.0)."""
        return len(self.resolved_chunks) / self.K

    def _gaussian_elimination(self) -> None:
        """GF(2) Gaussian elimination to resolve remaining linear dependencies."""
        if len(self.resolved_chunks) == self.K or not self.all_droplets:
            return
        pivot_rows: dict[int, tuple[int, bytearray]] = {}
        for mask, val in self.all_droplets:
            curr_mask = mask
            curr_val = bytearray(val)
            for col in range(self.K):
                if (curr_mask >> col) & 1:
                    if col in pivot_rows:
                        p_mask, p_val = pivot_rows[col]
                        curr_mask ^= p_mask
                        for b in range(self.chunk_size):
                            curr_val[b] ^= p_val[b]
                    else:
                        pivot_rows[col] = (curr_mask, curr_val)
                        break

        if len(pivot_rows) == self.K:
            # Full rank: perform back substitution
            for col in reversed(range(self.K)):
                c_mask, c_val = pivot_rows[col]
                for other_col in range(col + 1, self.K):
                    if (c_mask >> other_col) & 1:
                        c_mask ^= (1 << other_col)
                        _, o_val = pivot_rows[other_col]
                        for b in range(self.chunk_size):
                            c_val[b] ^= o_val[b]
                self.resolved_chunks[col] = bytes(c_val)

    def add_droplet(self, droplet: Droplet) -> bool:
        """Add a received droplet and run belief propagation. Returns True if complete."""
        if self.is_complete:
            return True
        if droplet.seed in self.seen_seeds:
            return self.is_complete
        self.seen_seeds.add(droplet.seed)

        # Regenerate PRNG state for this seed to determine chunk indices
        prng = random.Random(droplet.seed)
        degree = self.distribution.sample_degree(prng)
        indices = sorted(prng.sample(range(self.K), degree))

        # Store for Gaussian elimination fallback
        mask = 0
        for idx in indices:
            mask |= (1 << idx)
        self.all_droplets.append((mask, droplet.payload))

        payload = bytearray(droplet.payload)
        unresolved_indices = set()

        # Simplify using already resolved chunks
        for idx in indices:
            if idx in self.resolved_chunks:
                res_chunk = self.resolved_chunks[idx]
                for b in range(self.chunk_size):
                    payload[b] ^= res_chunk[b]
            else:
                unresolved_indices.add(idx)

        # If degree is already 1, we resolved a chunk!
        if len(unresolved_indices) == 1:
            chunk_idx = next(iter(unresolved_indices))
            self._resolve_chunk(chunk_idx, bytes(payload))
            self._propagate()
        elif len(unresolved_indices) > 1:
            droplet_id = self.droplet_counter
            self.droplet_counter += 1
            self.droplets[droplet_id] = (unresolved_indices, payload)
            for idx in unresolved_indices:
                self.chunk_to_droplets[idx].add(droplet_id)

        return self.is_complete

    def _resolve_chunk(self, chunk_idx: int, data: bytes) -> None:
        """Store newly resolved chunk."""
        if chunk_idx in self.resolved_chunks:
            return
        self.resolved_chunks[chunk_idx] = data

    def _propagate(self) -> None:
        """Iteratively peel solved chunks from pending droplets (Belief Propagation)."""
        queue = list(self.resolved_chunks.keys())
        processed = set()

        while queue:
            curr_chunk_idx = queue.pop(0)
            if curr_chunk_idx in processed:
                continue
            processed.add(curr_chunk_idx)

            curr_data = self.resolved_chunks[curr_chunk_idx]
            affected_droplet_ids = list(self.chunk_to_droplets[curr_chunk_idx])

            for d_id in affected_droplet_ids:
                if d_id not in self.droplets:
                    continue
                indices, payload = self.droplets[d_id]
                if curr_chunk_idx in indices:
                    indices.remove(curr_chunk_idx)
                    for b in range(self.chunk_size):
                        payload[b] ^= curr_data[b]

                    if len(indices) == 1:
                        new_chunk_idx = next(iter(indices))
                        self._resolve_chunk(new_chunk_idx, bytes(payload))
                        del self.droplets[d_id]
                        queue.append(new_chunk_idx)
                    elif len(indices) == 0:
                        del self.droplets[d_id]

    def reconstruct(self) -> bytes:
        """Assemble all resolved chunks into contiguous original bytes."""
        if not self.is_complete:
            raise ValueError(
                f"Cannot reconstruct: only {len(self.resolved_chunks)}/{self.K} chunks resolved"
            )
        ordered_chunks = [self.resolved_chunks[i] for i in range(self.K)]
        return b"".join(ordered_chunks)

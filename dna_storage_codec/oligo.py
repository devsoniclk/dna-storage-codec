"""Physical oligonucleotide assembly, framing, and disassembly."""

import random
from dataclasses import dataclass

from dna_storage_codec.biochemical import (
    DEFAULT_FWD_PRIMER,
    DEFAULT_REV_PRIMER,
    bytes_to_dna,
    dna_to_bytes,
    reverse_complement,
)
from dna_storage_codec.fountain import Droplet
from dna_storage_codec.reed_solomon import ReedSolomonError, rs_decode, rs_encode

# Fixed 32-bit mask to prevent homopolymers in integer seed headers (CGAT-GATC-ATCG-TCGA)
SEED_MASK = 0x638D36D8


def _whiten_payload(payload: bytes, seed: int) -> bytes:
    """Deterministic pseudo-random keystream for payload scrambling/whitening.

    Eliminates homopolymer runs in repetitive or zero-padded data and diffuses
    secondary structures across candidate seeds (Erlich & Zielinski 2017).
    """
    prng = random.Random(seed ^ 0x5A5A5A5A)
    keystream = bytes(prng.getrandbits(8) for _ in range(len(payload)))
    return bytes(a ^ b for a, b in zip(payload, keystream))


@dataclass
class Oligo:
    """A synthesized DNA oligonucleotide holding addressing, payload, and ECC."""
    seed: int
    payload_bytes: bytes
    parity_bytes: bytes
    sequence: str
    fwd_primer: str = DEFAULT_FWD_PRIMER
    rev_primer: str = DEFAULT_REV_PRIMER
    total_chunks: int = 0

    @property
    def length(self) -> int:
        return len(self.sequence)


def assemble_oligo(
    droplet: Droplet,
    rs_nsym: int = 4,
    fwd_primer: str = DEFAULT_FWD_PRIMER,
    rev_primer: str = DEFAULT_REV_PRIMER,
) -> Oligo:
    """Assemble a droplet into a full physical oligonucleotide sequence."""
    masked_seed = (droplet.seed ^ SEED_MASK).to_bytes(4, byteorder="big")
    whitened_payload = _whiten_payload(droplet.payload, droplet.seed)
    raw_message = masked_seed + whitened_payload
    encoded_message = rs_encode(raw_message, rs_nsym)
    parity_bytes = encoded_message[len(raw_message) :]

    internal_dna = bytes_to_dna(encoded_message)
    full_sequence = fwd_primer + internal_dna + rev_primer

    return Oligo(
        seed=droplet.seed,
        payload_bytes=droplet.payload,
        parity_bytes=parity_bytes,
        sequence=full_sequence,
        fwd_primer=fwd_primer,
        rev_primer=rev_primer,
        total_chunks=droplet.total_chunks,
    )


def disassemble_oligo(
    sequence: str,
    chunk_size: int,
    rs_nsym: int = 4,
    fwd_primer: str = DEFAULT_FWD_PRIMER,
    rev_primer: str = DEFAULT_REV_PRIMER,
) -> Droplet | None:
    """Parse, error-correct, and extract a droplet from a sequenced read."""
    seq_upper = sequence.upper()
    start_idx = 0
    end_idx = len(seq_upper)
    expected_nt = (4 + chunk_size + rs_nsym) * 4

    fwd_idx = seq_upper.find(fwd_primer)
    rev_idx = seq_upper.rfind(rev_primer)
    if fwd_idx != -1:
        start_idx = fwd_idx + len(fwd_primer)
    elif rev_idx >= expected_nt:
        # Forward primer damaged by a sequencing error: anchor on the reverse primer.
        start_idx = rev_idx - expected_nt
    elif rev_idx == -1 and len(seq_upper) == len(fwd_primer) + expected_nt + len(rev_primer):
        # Neither primer matched exactly, but the read has exactly the full oligo
        # length, so both primers are present with substitutions: parse the payload
        # at its standard offset.
        start_idx = len(fwd_primer)

    if rev_idx != -1 and rev_idx >= start_idx:
        end_idx = rev_idx

    internal_dna = seq_upper[start_idx:end_idx]

    if len(internal_dna) < expected_nt:
        return None
    internal_dna = internal_dna[:expected_nt]
    if fwd_idx != -1 and rev_idx != -1 and end_idx - start_idx != expected_nt:
        # Both primers matched but the payload between them has the wrong length,
        # so the read carries an insertion or deletion. Every base after it is
        # shifted, and Reed-Solomon would sometimes "correct" the shifted bytes into
        # a wrong but valid codeword that silently corrupts the fountain decode.
        return None

    try:
        raw_bytes = dna_to_bytes(internal_dna)
        corrected = rs_decode(raw_bytes, rs_nsym)
        if len(corrected) < 4:
            return None
        raw_seed = int.from_bytes(corrected[:4], byteorder="big")
        seed = raw_seed ^ SEED_MASK
        whitened_payload = corrected[4:]
        if len(whitened_payload) != chunk_size:
            return None
        payload = _whiten_payload(whitened_payload, seed)
        return Droplet(seed=seed, degree=0, chunk_indices=[], payload=payload)
    except (ReedSolomonError, ValueError):
        return None


def disassemble_read(
    sequence: str,
    chunk_size: int,
    rs_nsym: int = 4,
    fwd_primer: str = DEFAULT_FWD_PRIMER,
    rev_primer: str = DEFAULT_REV_PRIMER,
) -> Droplet | None:
    """Extract a droplet from a read sequenced from either strand.

    Sequencers report reads in both orientations. If the read does not parse as
    written and carries a reverse-complemented primer, it is flipped and parsed
    again. Reads with no primer in either orientation are not flipped, so a failed
    read gets no second chance at a spurious Reed-Solomon match.
    """
    droplet = disassemble_oligo(sequence, chunk_size, rs_nsym, fwd_primer, rev_primer)
    if droplet is not None:
        return droplet
    seq_upper = sequence.upper()
    if reverse_complement(rev_primer) in seq_upper or reverse_complement(fwd_primer) in seq_upper:
        return disassemble_oligo(
            reverse_complement(seq_upper), chunk_size, rs_nsym, fwd_primer, rev_primer
        )
    return None

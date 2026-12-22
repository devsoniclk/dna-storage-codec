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


def _within_one_edit(a: str, b: str) -> bool:
    """Return True if one substitution, insertion or deletion at most turns a into b."""
    if len(a) == len(b):
        return sum(x != y for x, y in zip(a, b)) <= 1
    if abs(len(a) - len(b)) != 1:
        return False
    if len(a) > len(b):
        a, b = b, a
    i = 0
    while i < len(a) and a[i] == b[i]:
        i += 1
    return a[i:] == b[i + 1 :]


def _primer_adjoins(flank: str, primer: str, before: bool) -> bool:
    """Return True if the primer, with one sequencing error at most, touches the payload.

    ``flank`` is the read outside the payload: everything before it when ``before``
    is set, everything after it otherwise. An empty flank means the primer was
    trimmed off exactly at the payload boundary.
    """
    n = len(primer)
    if len(flank) < n - 1:
        # The read ends inside the primer (or the primer was trimmed off): what
        # is left of it must match exactly.
        return primer.endswith(flank) if before else primer.startswith(flank)
    for k in (n - 1, n, n + 1):
        if k <= len(flank):
            part = flank[-k:] if before else flank[:k]
            if _within_one_edit(part, primer):
                return True
    return False


def _payload_start(
    seq: str, expected_nt: int, fwd_primer: str, rev_primer: str
) -> int | None:
    """Locate the payload in a read, or return None if its position cannot be trusted.

    An insertion or deletion shifts every base after it, and Reed-Solomon then
    "corrects" roughly one shifted read in a hundred into a wrong but valid
    codeword that silently corrupts the fountain decode. So a payload position is
    accepted only when the primers on both sides agree with it: an exact primer
    match, or a primer with at most one sequencing error right next to the payload.
    """
    fwd_idx = seq.find(fwd_primer)
    rev_idx = seq.rfind(rev_primer)
    if fwd_idx != -1:
        start = fwd_idx + len(fwd_primer)
        if rev_idx >= start:
            # Both primers matched: the payload must fill the gap between them exactly.
            return start if rev_idx - start == expected_nt else None
        tail = seq[start + expected_nt :]
        if len(seq) - start < expected_nt or not _primer_adjoins(tail, rev_primer, False):
            return None
        return start
    if rev_idx != -1:
        # Forward primer damaged by a sequencing error: anchor on the reverse primer.
        start = rev_idx - expected_nt
        if start < 0 or not _primer_adjoins(seq[:start], fwd_primer, True):
            return None
        return start
    n_fwd, n_rev = len(fwd_primer), len(rev_primer)
    if len(seq) == n_fwd + expected_nt + n_rev:
        # Neither primer matched exactly, but the read has the full oligo length:
        # parse the payload at its standard offset if both primers are only
        # slightly damaged.
        head, tail = seq[:n_fwd], seq[n_fwd + expected_nt :]
        if _within_one_edit(head, fwd_primer) and _within_one_edit(tail, rev_primer):
            return n_fwd
        return None
    if len(seq) == expected_nt:
        # A read already trimmed of both primers.
        return 0
    return None


def disassemble_oligo(
    sequence: str,
    chunk_size: int,
    rs_nsym: int = 4,
    fwd_primer: str = DEFAULT_FWD_PRIMER,
    rev_primer: str = DEFAULT_REV_PRIMER,
) -> Droplet | None:
    """Parse, error-correct, and extract a droplet from a sequenced read.

    Matching ignores case, in the read and in the primers alike.
    """
    seq_upper = sequence.upper()
    fwd_primer, rev_primer = fwd_primer.upper(), rev_primer.upper()
    expected_nt = (4 + chunk_size + rs_nsym) * 4
    start_idx = _payload_start(seq_upper, expected_nt, fwd_primer, rev_primer)
    if start_idx is None:
        return None
    internal_dna = seq_upper[start_idx : start_idx + expected_nt]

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
    fwd_primer, rev_primer = fwd_primer.upper(), rev_primer.upper()
    if reverse_complement(rev_primer) in seq_upper or reverse_complement(fwd_primer) in seq_upper:
        return disassemble_oligo(
            reverse_complement(seq_upper), chunk_size, rs_nsym, fwd_primer, rev_primer
        )
    return None

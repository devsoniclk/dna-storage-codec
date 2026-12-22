"""Reads whose primers do not confirm the payload position must not be miscorrected."""

import random

from dna_storage_codec.channel import NoisyChannelSimulator
from dna_storage_codec.codec import DNAStorageCodec
from dna_storage_codec.fountain import Droplet
from dna_storage_codec.oligo import assemble_oligo, disassemble_oligo

PAYLOAD = b"PRIMER_FRAME_REGRESSION_TEST_32B"  # 32 bytes


def _sequence(seed: int) -> str:
    droplet = Droplet(seed=seed, degree=1, chunk_indices=[0], payload=PAYLOAD)
    return assemble_oligo(droplet, rs_nsym=4).sequence


def _substitute(seq: str, pos: int) -> str:
    return seq[:pos] + ("A" if seq[pos] != "A" else "C") + seq[pos + 1 :]


def test_deletion_with_damaged_reverse_primer_is_rejected() -> None:
    """The forward primer anchors the read, but nothing confirms where the payload ends.

    Before the fix this read decoded to seed 2 with a wrong payload, which the
    fountain decoder then trusted.
    """
    seq = _sequence(2)
    read = _substitute(seq[:104] + seq[105:], 185)
    assert disassemble_oligo(read, chunk_size=32, rs_nsym=4) is None


def test_deletion_with_damaged_forward_primer_is_rejected() -> None:
    seq = _sequence(1)
    read = _substitute(seq[:51] + seq[52:], 5)
    assert disassemble_oligo(read, chunk_size=32, rs_nsym=4) is None


def test_overlong_read_without_primers_is_rejected() -> None:
    """Neither primer matches and the length is wrong, so no offset can be trusted."""
    seq = _sequence(1)
    read = _substitute(_substitute(seq[:70] + "C" + seq[70:], 5), 190)
    assert disassemble_oligo(read, chunk_size=32, rs_nsym=4) is None


def test_reads_with_one_damaged_primer_still_decode() -> None:
    seq = _sequence(5)
    reads = [
        _substitute(seq, 190),  # substitution in the reverse primer
        seq[:185] + seq[186:],  # deletion in the reverse primer
        _substitute(seq, 190) + "ACGTAC",  # damaged reverse primer, trailing bases
        _substitute(seq, 5),  # substitution in the forward primer
        seq[:5] + "G" + seq[5:],  # insertion in the forward primer
        seq[20:],  # forward primer trimmed off
        seq[:-20],  # reverse primer trimmed off
        seq[:-12],  # read cut off inside the reverse primer
        seq[12:],  # read starting inside the forward primer
    ]
    for read in reads:
        recovered = disassemble_oligo(read, chunk_size=32, rs_nsym=4)
        assert recovered is not None, read
        assert recovered.seed == 5
        assert recovered.payload == PAYLOAD


def test_noisy_channel_decode_is_not_silently_corrupted() -> None:
    """With the README channel settings this pool used to decode to the wrong bytes."""
    data = random.Random(7).randbytes(3000)
    codec = DNAStorageCodec(chunk_size=32, rs_nsym=4)
    oligos, metadata = codec.encode(data, redundancy=2.5)
    reads = NoisyChannelSimulator(p_sub=0.005, p_drop=0.15, seed=12).simulate(oligos)
    assert codec.decode(reads, total_chunks=metadata.total_chunks) == data

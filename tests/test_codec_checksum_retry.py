"""Decoding with the payload checksum retries around reads that decode wrongly.

A read with more errors than Reed-Solomon can correct is occasionally
"corrected" into a different valid codeword. Its droplet then looks genuine and
corrupts the fountain decode. With the checksum known, decode tries again with
the reads in other orders, so the solution is built from a different subset.
"""

import hashlib

import pytest
from click.testing import CliRunner

from dna_storage_codec.cli import cli
from dna_storage_codec.codec import DNAStorageCodec, fasta_header_params
from dna_storage_codec.fountain import Droplet
from dna_storage_codec.oligo import assemble_oligo

DATA = bytes(range(256)) * 2


def _reads_with_miscorrected_first_read():
    codec = DNAStorageCodec()
    oligos, meta = codec.encode(DATA, redundancy=2.0)
    # A valid codeword for the first oligo's seed whose payload is wrong: what a
    # Reed-Solomon miscorrection of a badly damaged read produces.
    genuine = oligos[0]
    wrong_payload = bytes([genuine.payload_bytes[0] ^ 0xFF]) + genuine.payload_bytes[1:]
    bad = assemble_oligo(
        Droplet(seed=genuine.seed, degree=0, chunk_indices=[], payload=wrong_payload),
        rs_nsym=codec.rs_nsym,
    )
    return codec, meta, [bad.sequence] + [o.sequence for o in oligos]


def test_a_miscorrected_read_corrupts_a_decode_without_the_checksum() -> None:
    codec, meta, reads = _reads_with_miscorrected_first_read()
    try:
        recovered = codec.decode(reads, total_chunks=meta.total_chunks)
    except ValueError as e:
        assert "framing" in str(e)
    else:
        assert recovered != DATA


def test_decode_with_checksum_recovers_around_a_miscorrected_read() -> None:
    codec, meta, reads = _reads_with_miscorrected_first_read()
    recovered = codec.decode(
        reads, total_chunks=meta.total_chunks, expected_sha256=meta.sha256_checksum
    )
    assert recovered == DATA


def test_decode_with_checksum_fails_when_no_read_order_matches() -> None:
    codec = DNAStorageCodec()
    oligos, meta = codec.encode(DATA, redundancy=2.0)
    reads = [o.sequence for o in oligos]
    with pytest.raises(ValueError, match="checksum mismatch"):
        codec.decode(
            reads,
            total_chunks=meta.total_chunks,
            expected_sha256=hashlib.sha256(b"other data").hexdigest(),
        )


def test_decode_with_checksum_still_reports_too_few_reads() -> None:
    codec = DNAStorageCodec()
    oligos, meta = codec.encode(DATA, redundancy=2.0)
    reads = [o.sequence for o in oligos][: meta.total_chunks]
    reads = reads[:-1] + reads[:1]
    with pytest.raises(ValueError, match="More sequenced reads needed"):
        codec.decode(
            reads, total_chunks=meta.total_chunks, expected_sha256=meta.sha256_checksum
        )


def test_cli_decode_recovers_around_a_miscorrected_read(tmp_path) -> None:
    _, meta, reads = _reads_with_miscorrected_first_read()
    params = fasta_header_params(
        meta.total_chunks, meta.chunk_size, meta.rs_nsym, meta.sha256_checksum
    )
    pool = tmp_path / "reads.fasta"
    pool.write_text(
        "".join(f">read_{i:05d}{params}\n{read}\n" for i, read in enumerate(reads)),
        encoding="utf-8",
    )
    out = tmp_path / "out.bin"
    res = CliRunner().invoke(cli, ["decode", "-i", str(pool), "-o", str(out)])
    assert res.exit_code == 0, res.output
    assert "verified" in res.output
    assert out.read_bytes() == DATA

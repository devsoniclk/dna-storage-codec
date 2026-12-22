"""FASTA pools record chunk size and parity count so decode can find them."""

import hashlib

from click.testing import CliRunner

from dna_storage_codec.cli import cli
from dna_storage_codec.codec import DNAStorageCodec

DATA = bytes(range(200))


def _encode(tmp_path, *options: str) -> str:
    src = tmp_path / "data.bin"
    src.write_bytes(DATA)
    pool = str(tmp_path / "pool.fasta")
    res = CliRunner().invoke(cli, ["encode", "-i", str(src), "-o", pool, "-r", "1.6", *options])
    assert res.exit_code == 0, res.output
    return pool


def test_decode_fasta_uses_header_chunk_size_and_parity(tmp_path) -> None:
    pool = _encode(tmp_path, "-c", "16", "--rs-nsym", "6")
    with open(pool, encoding="utf-8") as f:
        assert "_C_16_R_6_S_" in f.readline()
    out = tmp_path / "out.bin"
    res = CliRunner().invoke(cli, ["decode", "-i", pool, "-o", str(out)])
    assert res.exit_code == 0, res.output
    assert out.read_bytes() == DATA


def test_simulate_carries_chunk_size_and_parity(tmp_path) -> None:
    pool = _encode(tmp_path, "-c", "16", "--rs-nsym", "6")
    reads = str(tmp_path / "reads.fasta")
    res_sim = CliRunner().invoke(
        cli,
        [
            "simulate", "-i", pool, "-o", reads,
            "--p-sub", "0", "--p-ins", "0", "--p-del", "0", "--p-drop", "0",
        ],
    )
    assert res_sim.exit_code == 0, res_sim.output
    out = tmp_path / "out.bin"
    res = CliRunner().invoke(cli, ["decode", "-i", reads, "-o", str(out)])
    assert res.exit_code == 0, res.output
    assert out.read_bytes() == DATA


def test_explicit_options_override_headers(tmp_path) -> None:
    pool = _encode(tmp_path, "-c", "16", "--rs-nsym", "6")
    res = CliRunner().invoke(
        cli, ["decode", "-i", pool, "-o", str(tmp_path / "out.bin"), "-c", "32"]
    )
    assert res.exit_code == 1


def test_headers_with_only_k_still_decode_with_defaults(tmp_path) -> None:
    pool = DNAStorageCodec().encode(DATA, redundancy=1.6)
    lines = [
        f">oligo_{i:05d}_seed_{o.seed}_K_{pool.metadata.total_chunks}\n{o.sequence}\n"
        for i, o in enumerate(pool.oligos)
    ]
    path = tmp_path / "old.fasta"
    path.write_text("".join(lines), encoding="utf-8")
    out = tmp_path / "out.bin"
    res = CliRunner().invoke(cli, ["decode", "-i", str(path), "-o", str(out)])
    assert res.exit_code == 0, res.output
    assert out.read_bytes() == DATA


def test_to_fasta_records_chunk_size_and_parity() -> None:
    pool = DNAStorageCodec(chunk_size=8, rs_nsym=2).encode(DATA, redundancy=1.4)
    header = pool.to_fasta().splitlines()[0]
    assert header.endswith(
        f"_K_{pool.metadata.total_chunks}_C_8_R_2_S_{hashlib.sha256(DATA).hexdigest()}"
    )


def test_fasta_headers_record_the_payload_checksum(tmp_path) -> None:
    pool = _encode(tmp_path)
    with open(pool, encoding="utf-8") as f:
        assert f.readline().strip().endswith(f"_S_{hashlib.sha256(DATA).hexdigest()}")


def test_simulate_carries_the_checksum(tmp_path) -> None:
    pool = _encode(tmp_path)
    reads = tmp_path / "reads.fasta"
    res = CliRunner().invoke(cli, ["simulate", "-i", pool, "-o", str(reads), "--p-drop", "0"])
    assert res.exit_code == 0, res.output
    assert f"_S_{hashlib.sha256(DATA).hexdigest()}" in reads.read_text(encoding="utf-8")


def test_decode_fasta_refuses_output_that_fails_the_checksum(tmp_path) -> None:
    """A FASTA decode that recovers the wrong bytes must fail, not write them."""
    encoded = _encode(tmp_path)
    good = hashlib.sha256(DATA).hexdigest()
    other = hashlib.sha256(b"something else").hexdigest()
    with open(encoded, encoding="utf-8") as f:
        text = f.read()
    pool = tmp_path / "tampered.fasta"
    pool.write_text(text.replace(good, other), encoding="utf-8")
    out = tmp_path / "out.bin"
    res = CliRunner().invoke(cli, ["decode", "-i", str(pool), "-o", str(out)])
    assert res.exit_code == 1
    assert "checksum mismatch" in res.output
    assert not out.exists()


def test_decode_fasta_reports_a_verified_checksum(tmp_path) -> None:
    out = tmp_path / "out.bin"
    res = CliRunner().invoke(cli, ["decode", "-i", _encode(tmp_path), "-o", str(out)])
    assert res.exit_code == 0, res.output
    assert "verified" in res.output
    assert out.read_bytes() == DATA

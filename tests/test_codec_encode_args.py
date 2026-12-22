"""encode() rejects arguments it cannot honour with a clear ValueError."""

import math

import pytest
from click.testing import CliRunner

from dna_storage_codec.cli import cli
from dna_storage_codec.codec import DNAStorageCodec

DATA = b"seed and redundancy argument checks"


@pytest.mark.parametrize("redundancy", [math.nan, math.inf, 0.0, -1.0, 0.5])
def test_encode_rejects_unusable_redundancy(redundancy: float) -> None:
    with pytest.raises(ValueError, match="redundancy"):
        DNAStorageCodec().encode(DATA, redundancy=redundancy)


@pytest.mark.parametrize("start_seed", [-1, 2**32])
def test_encode_rejects_seed_outside_32_bit_header(start_seed: int) -> None:
    """Seeds travel in a 4 byte header, so only 0 .. 2**32 - 1 can be written."""
    with pytest.raises(ValueError, match="start_seed"):
        DNAStorageCodec().encode(DATA, start_seed=start_seed)


def test_encode_reports_running_out_of_seeds() -> None:
    with pytest.raises(ValueError, match="seed"):
        DNAStorageCodec().encode(DATA, start_seed=2**32 - 3)


def test_encode_rejects_non_positive_rejection_limit() -> None:
    with pytest.raises(ValueError, match="max_consecutive_rejections"):
        DNAStorageCodec().encode(DATA, max_consecutive_rejections=0)


def test_encode_accepts_highest_seeds_when_they_suffice() -> None:
    codec = DNAStorageCodec()
    pool = codec.encode(DATA, redundancy=1.0, start_seed=2**32 - 5000)
    assert max(o.seed for o in pool.oligos) <= 2**32 - 1
    reads = [o.sequence for o in pool.oligos]
    assert codec.decode(reads, total_chunks=pool.metadata.total_chunks) == DATA


@pytest.mark.parametrize("command", ["encode", "benchmark"])
def test_cli_reports_unusable_redundancy(tmp_path, command) -> None:
    src = tmp_path / "data.bin"
    src.write_bytes(DATA)
    args = ["--redundancy", "0.5"]
    if command == "encode":
        args = ["-i", str(src), "-o", str(tmp_path / "pool.fasta"), *args]
    res = CliRunner().invoke(cli, [command, *args])
    assert res.exit_code in (1, 2)
    assert isinstance(res.exception, SystemExit)
    assert "redundancy" in res.output

"""Bad options and missing files must produce a short error, not a traceback."""

import gzip
import os

import pytest
from click.testing import CliRunner

from dna_storage_codec.cli import cli


@pytest.fixture()
def data_file(tmp_path):
    path = tmp_path / "data.bin"
    path.write_bytes(b"error reporting payload")
    return str(path)


@pytest.mark.parametrize(
    "options, message",
    [
        (["--chunk-size", "0"], "chunk_size must be at least 1"),
        (["--rs-nsym", "300"], "exceeds the GF(2^8) limit"),
        (["--min-gc", "70", "--max-gc", "50"], "GC bounds must satisfy"),
        (["--max-homopolymer", "0"], "max_homopolymer must be at least 1"),
    ],
)
def test_encode_reports_invalid_codec_options(data_file, tmp_path, options, message) -> None:
    out = str(tmp_path / "pool.fasta")
    res = CliRunner().invoke(cli, ["encode", "-i", data_file, "-o", out, *options])
    assert res.exit_code == 1
    assert isinstance(res.exception, SystemExit)
    assert message in res.output
    assert not os.path.exists(out)


def test_decode_reports_invalid_codec_options(data_file, tmp_path) -> None:
    pool = str(tmp_path / "pool.fasta")
    res_enc = CliRunner().invoke(cli, ["encode", "-i", data_file, "-o", pool])
    assert res_enc.exit_code == 0
    res = CliRunner().invoke(
        cli, ["decode", "-i", pool, "-o", str(tmp_path / "out.bin"), "--chunk-size", "0"]
    )
    assert res.exit_code == 1
    assert isinstance(res.exception, SystemExit)
    assert "chunk_size must be at least 1" in res.output


def test_decode_failure_message_is_not_doubled(tmp_path) -> None:
    pool = tmp_path / "reads.fasta"
    pool.write_text(">read_00000_K_3\nACGTACGTACGT\n", encoding="utf-8")
    res = CliRunner().invoke(cli, ["decode", "-i", str(pool), "-o", str(tmp_path / "o.bin")])
    assert res.exit_code == 1
    assert res.output.count("Decoding failed") == 1


@pytest.mark.parametrize("command", ["encode", "decode", "simulate", "validate"])
def test_missing_input_file_is_a_usage_error(tmp_path, command) -> None:
    missing = str(tmp_path / "missing.fasta")
    args = [command, "-i", missing]
    if command != "validate":
        args += ["-o", str(tmp_path / "out")]
    res = CliRunner().invoke(cli, args)
    assert res.exit_code == 2
    assert isinstance(res.exception, SystemExit)
    assert "does not exist" in res.output


@pytest.mark.parametrize("sizes", ["abc", "128,,x", "-5"])
def test_benchmark_rejects_bad_sizes(sizes) -> None:
    res = CliRunner().invoke(cli, ["benchmark", "--sizes", sizes])
    assert res.exit_code == 2
    assert isinstance(res.exception, SystemExit)
    assert "--sizes" in res.output


@pytest.mark.parametrize("command", ["encode", "decode", "simulate"])
@pytest.mark.parametrize("target", ["missing_dir/out", "a_directory"])
def test_unwritable_output_is_reported_without_traceback(
    data_file, tmp_path, command, target
) -> None:
    (tmp_path / "a_directory").mkdir()
    pool = str(tmp_path / "pool.fasta")
    if command == "encode":
        source = data_file
    else:
        res_enc = CliRunner().invoke(cli, ["encode", "-i", data_file, "-o", pool])
        assert res_enc.exit_code == 0, res_enc.output
        source = pool
    out = str(tmp_path / target)
    res = CliRunner().invoke(cli, [command, "-i", source, "-o", out])
    assert res.exit_code == 1
    assert isinstance(res.exception, SystemExit)
    assert "cannot write" in res.output


@pytest.mark.parametrize("command", ["decode", "simulate", "validate"])
def test_input_that_is_not_utf8_text_is_reported(tmp_path, command) -> None:
    """A gzipped pool or the original binary file used to end in UnicodeDecodeError."""
    path = tmp_path / "pool.fasta.gz"
    path.write_bytes(gzip.compress(b">oligo_00000_seed_1_K_1\nACGTACGTACGT\n"))
    args = [command, "-i", str(path)]
    if command != "validate":
        args += ["-o", str(tmp_path / "out")]
    res = CliRunner().invoke(cli, args)
    assert res.exit_code == 1, res.output
    assert isinstance(res.exception, SystemExit)
    assert "not a UTF-8 text" in res.output
    assert not (tmp_path / "out").exists()

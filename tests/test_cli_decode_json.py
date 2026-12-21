"""Tests for decoding JSON pools, which carry their own encoding metadata."""

import json
import os
import tempfile

from click.testing import CliRunner

from dna_storage_codec.cli import cli


def _encode_json(runner: CliRunner, tmpdir: str, data: bytes) -> str:
    input_file = os.path.join(tmpdir, "sample.bin")
    json_file = os.path.join(tmpdir, "pool.json")
    with open(input_file, "wb") as f:
        f.write(data)
    res = runner.invoke(
        cli,
        ["encode", "-i", input_file, "-o", json_file, "-f", "json", "-c", "16", "--rs-nsym", "6"],
    )
    assert res.exit_code == 0
    return json_file


def test_cli_decode_json_uses_metadata_parameters() -> None:
    """A JSON pool records chunk size and parity; decode must not need them repeated."""
    runner = CliRunner()
    with tempfile.TemporaryDirectory() as tmpdir:
        test_data = bytes(range(200))
        json_file = _encode_json(runner, tmpdir, test_data)
        output_file = os.path.join(tmpdir, "recovered.bin")

        res_dec = runner.invoke(cli, ["decode", "-i", json_file, "-o", output_file])
        assert res_dec.exit_code == 0, res_dec.output
        assert "verified" in res_dec.output
        with open(output_file, "rb") as f:
            assert f.read() == test_data


def test_cli_decode_json_rejects_checksum_mismatch() -> None:
    """When the recovered bytes do not match the recorded SHA-256, decode must fail."""
    runner = CliRunner()
    with tempfile.TemporaryDirectory() as tmpdir:
        json_file = _encode_json(runner, tmpdir, bytes(range(200)))
        with open(json_file, encoding="utf-8") as f:
            pool = json.load(f)
        pool["metadata"]["sha256_checksum"] = "0" * 64
        with open(json_file, "w", encoding="utf-8") as f:
            json.dump(pool, f)

        output_file = os.path.join(tmpdir, "recovered.bin")
        res_dec = runner.invoke(cli, ["decode", "-i", json_file, "-o", output_file])
        assert res_dec.exit_code == 1
        assert "checksum" in res_dec.output.lower()
        assert not os.path.exists(output_file)

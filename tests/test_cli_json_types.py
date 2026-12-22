"""JSON pools with wrongly typed fields are reported as invalid, not as a traceback."""

import json

import pytest
from click.testing import CliRunner

from dna_storage_codec.cli import cli

DATA = bytes(range(120))


def _encode_json(tmp_path) -> dict:
    src = tmp_path / "data.bin"
    src.write_bytes(DATA)
    pool = tmp_path / "pool.json"
    res = CliRunner().invoke(cli, ["encode", "-i", str(src), "-o", str(pool), "-f", "json"])
    assert res.exit_code == 0, res.output
    return json.loads(pool.read_text(encoding="utf-8"))


def _args(command: str, pool: str, tmp_path) -> list[str]:
    args = [command, "-i", pool]
    if command != "validate":
        args += ["-o", str(tmp_path / "out")]
    return args


@pytest.mark.parametrize(
    "field, value",
    [
        ("chunk_size", "32"),
        ("chunk_size", 32.0),
        ("total_chunks", "5"),
        ("total_chunks", None),
        ("rs_nsym", True),
        ("sha256_checksum", 5),
    ],
)
@pytest.mark.parametrize("command", ["decode", "simulate", "validate"])
def test_wrongly_typed_metadata_is_rejected(tmp_path, command, field, value) -> None:
    pool = _encode_json(tmp_path)
    pool["metadata"][field] = value
    path = tmp_path / "bad.json"
    path.write_text(json.dumps(pool), encoding="utf-8")
    res = CliRunner().invoke(cli, _args(command, str(path), tmp_path))
    assert res.exit_code == 1
    assert isinstance(res.exception, SystemExit)
    assert "is not a valid JSON pool" in res.output
    assert field in res.output


@pytest.mark.parametrize("command", ["decode", "simulate", "validate"])
def test_non_string_sequence_is_rejected(tmp_path, command) -> None:
    pool = _encode_json(tmp_path)
    pool["oligos"][0]["sequence"] = 12345
    path = tmp_path / "bad.json"
    path.write_text(json.dumps(pool), encoding="utf-8")
    res = CliRunner().invoke(cli, _args(command, str(path), tmp_path))
    assert res.exit_code == 1
    assert isinstance(res.exception, SystemExit)
    assert "sequence must be a string" in res.output

"""JSON pools are recognised by their content wherever the CLI reads a pool."""

import pytest
from click.testing import CliRunner

from dna_storage_codec.cli import cli

DATA = bytes(range(150))


def _encode_json(tmp_path, name: str) -> str:
    src = tmp_path / "data.bin"
    src.write_bytes(DATA)
    pool = str(tmp_path / name)
    res = CliRunner().invoke(
        cli, ["encode", "-i", str(src), "-o", pool, "-f", "json", "-c", "16", "-r", "1.6"]
    )
    assert res.exit_code == 0, res.output
    return pool


@pytest.mark.parametrize("name", ["pool.txt", "POOL.JSON", "pool"])
def test_decode_reads_json_pool_without_json_extension(tmp_path, name) -> None:
    pool = _encode_json(tmp_path, name)
    out = tmp_path / "out.bin"
    res = CliRunner().invoke(cli, ["decode", "-i", pool, "-o", str(out)])
    assert res.exit_code == 0, res.output
    assert "verified" in res.output
    assert out.read_bytes() == DATA


def test_validate_audits_each_oligo_of_a_json_pool(tmp_path) -> None:
    pool = _encode_json(tmp_path, "pool.json")
    res = CliRunner().invoke(cli, ["validate", "--strict", "-i", pool])
    assert res.exit_code == 0, res.output
    assert "Pass Rate: 100.0%" in res.output


def test_simulate_reads_json_pool_and_keeps_parameters(tmp_path) -> None:
    pool = _encode_json(tmp_path, "pool.json")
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


def test_malformed_json_pool_is_reported(tmp_path) -> None:
    pool = tmp_path / "broken.json"
    pool.write_text('{"oligos": [', encoding="utf-8")
    res = CliRunner().invoke(cli, ["decode", "-i", str(pool), "-o", str(tmp_path / "o.bin")])
    assert res.exit_code == 1
    assert isinstance(res.exception, SystemExit)
    assert "not a valid JSON pool" in res.output

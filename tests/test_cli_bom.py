"""Pools saved with a UTF-8 byte order mark are read like any other pool.

Some Windows editors and tools prefix UTF-8 text with a byte order mark. Left in
place it hid the first FASTA header, which was then parsed as bases, and made a
JSON pool look like FASTA.
"""

import codecs

from click.testing import CliRunner

from dna_storage_codec.cli import cli

DATA = bytes(range(150))


def _encode_with_bom(tmp_path, fmt: str) -> str:
    src = tmp_path / "data.bin"
    src.write_bytes(DATA)
    pool = tmp_path / f"pool.{fmt}"
    res = CliRunner().invoke(
        cli, ["encode", "-i", str(src), "-o", str(pool), "-f", fmt, "-c", "16", "-r", "1.6"]
    )
    assert res.exit_code == 0, res.output
    pool.write_bytes(codecs.BOM_UTF8 + pool.read_bytes())
    return str(pool)


def test_validate_does_not_read_a_bom_fasta_header_as_bases(tmp_path) -> None:
    pool = _encode_with_bom(tmp_path, "fasta")
    res = CliRunner().invoke(cli, ["validate", "--strict", "-i", pool])
    assert res.exit_code == 0, res.output
    assert "Pass Rate: 100.0%" in res.output


def test_decode_reads_a_bom_json_pool(tmp_path) -> None:
    pool = _encode_with_bom(tmp_path, "json")
    out = tmp_path / "out.bin"
    res = CliRunner().invoke(cli, ["decode", "-i", pool, "-o", str(out)])
    assert res.exit_code == 0, res.output
    assert "verified" in res.output
    assert out.read_bytes() == DATA

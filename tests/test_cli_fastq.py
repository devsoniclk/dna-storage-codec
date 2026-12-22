"""Sequencers write reads as FASTQ, so decode, simulate and validate read it too.

Before, a FASTQ file was parsed as FASTA: having no ``>`` header, every header,
base, separator and quality line was joined into one long "sequence".
"""

from click.testing import CliRunner

from dna_storage_codec.cli import cli

DATA = bytes(range(200))


def _fasta_to_fastq(fasta: str, wrap: int | None = None) -> str:
    """Rewrite FASTA records as FASTQ, with quality lines that start with '@' and '+'."""
    out = []
    lines = [line for line in fasta.splitlines() if line]
    for header, seq in zip(lines[::2], lines[1::2]):
        quality = ("@+I" * len(seq))[: len(seq)]
        if wrap:
            seq_lines = [seq[i : i + wrap] for i in range(0, len(seq), wrap)]
            qual_lines = [quality[i : i + wrap] for i in range(0, len(quality), wrap)]
        else:
            seq_lines, qual_lines = [seq], [quality]
        out += ["@" + header[1:], *seq_lines, "+", *qual_lines]
    return "\n".join(out) + "\n"


def _encode(tmp_path) -> str:
    src = tmp_path / "data.bin"
    src.write_bytes(DATA)
    pool = tmp_path / "pool.fasta"
    res = CliRunner().invoke(cli, ["encode", "-i", str(src), "-o", str(pool), "-r", "1.6"])
    assert res.exit_code == 0, res.output
    return pool.read_text()


def test_decode_reads_fastq(tmp_path) -> None:
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(_fasta_to_fastq(_encode(tmp_path)))
    out = tmp_path / "out.bin"
    res = CliRunner().invoke(cli, ["decode", "-i", str(fastq), "-o", str(out)])
    assert res.exit_code == 0, res.output
    assert "verified" in res.output
    assert out.read_bytes() == DATA


def test_decode_reads_multiline_fastq(tmp_path) -> None:
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(_fasta_to_fastq(_encode(tmp_path), wrap=60))
    out = tmp_path / "out.bin"
    res = CliRunner().invoke(cli, ["decode", "-i", str(fastq), "-o", str(out)])
    assert res.exit_code == 0, res.output
    assert out.read_bytes() == DATA


def test_validate_counts_every_fastq_read(tmp_path) -> None:
    fasta = _encode(tmp_path)
    count = fasta.count(">")
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(_fasta_to_fastq(fasta))
    res = CliRunner().invoke(cli, ["validate", "--strict", "-i", str(fastq)])
    assert res.exit_code == 0, res.output
    assert f"Total Audited: {count}" in res.output
    assert "Pass Rate: 100.0%" in res.output


def test_simulate_reads_fastq(tmp_path) -> None:
    fasta = _encode(tmp_path)
    fastq = tmp_path / "pool.fastq"
    fastq.write_text(_fasta_to_fastq(fasta))
    reads = tmp_path / "reads.fasta"
    res = CliRunner().invoke(
        cli, ["simulate", "-i", str(fastq), "-o", str(reads), "--p-drop", "0"]
    )
    assert res.exit_code == 0, res.output
    assert reads.read_text().count(">") == fasta.count(">")


def test_truncated_fastq_is_reported(tmp_path) -> None:
    fastq = tmp_path / "reads.fastq"
    fastq.write_text("@read_1\nACGTACGT\n+\nIIII\n")
    res = CliRunner().invoke(cli, ["decode", "-i", str(fastq), "-o", str(tmp_path / "o")])
    assert res.exit_code == 1
    assert "not a valid FASTQ file" in res.output
    assert "8 bases but 4 quality scores" in res.output
    assert "Traceback" not in res.output

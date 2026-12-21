"""Tests for the dna-codec Click CLI commands."""

import os
import tempfile

from click.testing import CliRunner

from dna_storage_codec.cli import cli


def test_cli_version() -> None:
    """Test version option."""
    runner = CliRunner()
    result = runner.invoke(cli, ["--version"])
    assert result.exit_code == 0
    assert "0.1.0" in result.output


def test_cli_encode_decode_roundtrip_fasta() -> None:
    """Test full CLI pipeline with FASTA output format."""
    runner = CliRunner()
    with tempfile.TemporaryDirectory() as tmpdir:
        input_file = os.path.join(tmpdir, "test.txt")
        fasta_file = os.path.join(tmpdir, "pool.fasta")
        output_file = os.path.join(tmpdir, "recovered.txt")

        test_content = b"Molecular DNA Archival Storage - CLI Verification Test"
        with open(input_file, "wb") as f:
            f.write(test_content)

        # Encode
        res_enc = runner.invoke(
            cli,
            ["encode", "-i", input_file, "-o", fasta_file, "-f", "fasta", "-c", "16", "-r", "1.6"],
        )
        assert res_enc.exit_code == 0
        assert os.path.exists(fasta_file)

        # Decode
        res_dec = runner.invoke(
            cli,
            ["decode", "-i", fasta_file, "-o", output_file, "-c", "16"],
        )
        assert res_dec.exit_code == 0
        assert os.path.exists(output_file)

        with open(output_file, "rb") as f:
            recovered_content = f.read()

        assert recovered_content == test_content


def test_cli_encode_decode_json() -> None:
    """Test CLI encoding to JSON format with embedded metadata."""
    runner = CliRunner()
    with tempfile.TemporaryDirectory() as tmpdir:
        input_file = os.path.join(tmpdir, "sample.bin")
        json_file = os.path.join(tmpdir, "oligos.json")
        output_file = os.path.join(tmpdir, "recovered.bin")

        test_data = os.urandom(64)
        with open(input_file, "wb") as f:
            f.write(test_data)

        res_enc = runner.invoke(
            cli,
            ["encode", "-i", input_file, "-o", json_file, "-f", "json", "-c", "16", "-r", "1.8"],
        )
        assert res_enc.exit_code == 0

        # Decode directly using json file
        res_dec = runner.invoke(
            cli,
            ["decode", "-i", json_file, "-o", output_file, "-c", "16"],
        )
        assert res_dec.exit_code == 0

        with open(output_file, "rb") as f:
            recovered = f.read()
        assert recovered == test_data


def test_cli_simulate_and_validate() -> None:
    """Test channel simulation and constraint validation CLI commands."""
    runner = CliRunner()
    with tempfile.TemporaryDirectory() as tmpdir:
        input_file = os.path.join(tmpdir, "data.txt")
        fasta_file = os.path.join(tmpdir, "clean.fasta")
        degraded_file = os.path.join(tmpdir, "noisy.fasta")

        with open(input_file, "wb") as f:
            f.write(b"Channel simulation test input")

        runner.invoke(cli, ["encode", "-i", input_file, "-o", fasta_file, "-c", "16"])

        # Simulate
        res_sim = runner.invoke(
            cli,
            ["simulate", "-i", fasta_file, "-o", degraded_file, "--p-sub", "0.01", "--p-drop", "0.05"],
        )
        assert res_sim.exit_code == 0
        assert os.path.exists(degraded_file)

        # Validate clean FASTA
        res_val = runner.invoke(cli, ["validate", "-i", fasta_file])
        assert res_val.exit_code == 0
        assert "Pass Rate" in res_val.output

        # Validate single sequence string
        res_seq = runner.invoke(cli, ["validate", "-s", "ACGT" * 10])
        assert res_seq.exit_code == 0


def test_cli_benchmark() -> None:
    """Test benchmark command execution."""
    runner = CliRunner()
    res = runner.invoke(cli, ["benchmark", "--sizes", "64,128", "--redundancy", "1.5"])
    assert res.exit_code == 0
    assert "Synthetic Benchmark" in res.output


def test_cli_simulate_keeps_chunk_count_for_decode() -> None:
    """Reads written by simulate must still decode without passing -k by hand."""
    runner = CliRunner()
    with tempfile.TemporaryDirectory() as tmpdir:
        input_file = os.path.join(tmpdir, "data.bin")
        fasta_file = os.path.join(tmpdir, "pool.fasta")
        reads_file = os.path.join(tmpdir, "reads.fasta")
        output_file = os.path.join(tmpdir, "recovered.bin")

        test_data = bytes(range(256)) * 2
        with open(input_file, "wb") as f:
            f.write(test_data)

        res_enc = runner.invoke(cli, ["encode", "-i", input_file, "-o", fasta_file, "-r", "1.5"])
        assert res_enc.exit_code == 0

        # A noiseless channel isolates the header handling from decoding luck.
        res_sim = runner.invoke(
            cli,
            [
                "simulate", "-i", fasta_file, "-o", reads_file,
                "--p-sub", "0", "--p-ins", "0", "--p-del", "0", "--p-drop", "0",
            ],
        )
        assert res_sim.exit_code == 0

        with open(fasta_file, encoding="utf-8") as f:
            k_header = f.readline().strip().split("_K_")[1]
        with open(reads_file, encoding="utf-8") as f:
            assert f.readline().strip().endswith(f"_K_{k_header}")

        res_dec = runner.invoke(cli, ["decode", "-i", reads_file, "-o", output_file])
        assert res_dec.exit_code == 0
        with open(output_file, "rb") as f:
            assert f.read() == test_data

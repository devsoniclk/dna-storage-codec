"""Command-line interface for molecular DNA archival storage codec."""

import json
import math
import os
import re
import sys
import time
from typing import IO

import click
from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from dna_storage_codec.biochemical import (
    validate_oligo_constraints,
)
from dna_storage_codec.channel import NoisyChannelSimulator
from dna_storage_codec.codec import DNAStorageCodec, fasta_header_params
from dna_storage_codec.oligo import Oligo

console = Console()


# Header fields written by encode: source chunk count, chunk size and parity count,
# then the SHA-256 digest of the payload.
_HEADER_PARAM = re.compile(r"_([KCR])_(\d+)")
_HEADER_PARAM_NAMES = {"K": "total_chunks", "C": "chunk_size", "R": "rs_nsym"}
_HEADER_SHA256 = re.compile(r"_S_([0-9a-f]{64})(?![0-9a-f])")


def _collect_header_params(header: str, params: dict) -> None:
    """Add the codec parameters found in one FASTA or FASTQ header to ``params``."""
    for key, value in _HEADER_PARAM.findall(header):
        params.setdefault(_HEADER_PARAM_NAMES[key], int(value))
    digest = _HEADER_SHA256.search(header)
    if digest:
        params.setdefault("sha256_checksum", digest.group(1))


def _read_fasta(path: str) -> tuple[list[str], dict[str, int]]:
    """Parse sequences and any codec parameters recorded in the FASTA headers.

    The returned dict holds ``total_chunks``, ``chunk_size``, ``rs_nsym`` and
    ``sha256_checksum`` for each one found in a header (the first header that
    carries it wins).
    """
    sequences = []
    current_seq = []
    params: dict[str, int] = {}
    with open(path, "r", encoding="utf-8-sig") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                _collect_header_params(line, params)
                if current_seq:
                    sequences.append("".join(current_seq))
                    current_seq = []
            else:
                current_seq.append(line)
        if current_seq:
            sequences.append("".join(current_seq))
    return sequences, params


def _read_fastq(path: str) -> tuple[list[str], dict[str, int]]:
    """Parse the reads of a FASTQ file, as sequencers write them.

    Each record is an ``@`` header, the bases (possibly over several lines), a
    ``+`` line and as many quality characters as there are bases. Quality lines
    may themselves start with ``@`` or ``+``, so records are read by length rather
    than by their first character. Raises ``ValueError`` for a malformed record.
    """
    sequences = []
    params: dict[str, int] = {}
    with open(path, "r", encoding="utf-8-sig") as f:
        lines = enumerate((line.strip() for line in f), start=1)
        for number, line in lines:
            if not line:
                continue
            if not line.startswith("@"):
                raise ValueError(f"line {number}: expected an '@' read header, got {line[:20]!r}")
            header = line
            _collect_header_params(header, params)
            bases = []
            for number, line in lines:
                if line.startswith("+"):
                    break
                bases.append(line)
            else:
                raise ValueError(f"line {number}: read {header[:40]!r} has no '+' line")
            seq = "".join(bases)
            quality = 0
            while quality < len(seq):
                number, line = next(lines, (number, None))
                if line is None:
                    break
                quality += len(line)
            if quality != len(seq):
                raise ValueError(
                    f"line {number}: read {header[:40]!r} has {len(seq)} bases but "
                    f"{quality} quality scores"
                )
            sequences.append(seq)
    return sequences, params


def _read_pool(path: str) -> tuple[list[str], dict]:
    """Read sequences and encoding metadata from a JSON pool, FASTQ or FASTA file.

    A file whose first non blank character is ``{`` is a JSON pool written by
    ``encode -f json``; its ``metadata`` is returned. One starting with ``@`` is
    FASTQ, as sequencers write reads. Anything else is FASTA. For FASTQ and FASTA
    the parameters found in the headers are returned instead.
    """
    try:
        with open(path, "r", encoding="utf-8-sig") as f:
            head = f.read(4096).lstrip()
        if head.startswith("@"):
            try:
                return _read_fastq(path)
            except ValueError as e:
                console.print(f"[bold red]Error:[/bold red] {path} is not a valid FASTQ file: {e}")
                sys.exit(1)
        if not head.startswith("{"):
            return _read_fasta(path)
    except UnicodeDecodeError:
        # For example a gzipped pool, or the binary file that was encoded.
        console.print(
            f"[bold red]Error:[/bold red] {path} is not a UTF-8 text FASTA, FASTQ or JSON file"
        )
        sys.exit(1)
    try:
        with open(path, "r", encoding="utf-8-sig") as f:
            pool = json.load(f)
        reads = [item["sequence"] for item in pool.get("oligos", [])]
        if not all(isinstance(read, str) for read in reads):
            raise TypeError("every oligo sequence must be a string")
        meta = pool.get("metadata", {})
        if not isinstance(meta, dict):
            raise TypeError("metadata is not an object")
        for name in _HEADER_PARAM_NAMES.values():
            value = meta.get(name)
            if name in meta and (not isinstance(value, int) or isinstance(value, bool)):
                raise TypeError(f"metadata {name} must be an integer, got {value!r}")
        if "sha256_checksum" in meta and not isinstance(meta["sha256_checksum"], str):
            raise TypeError(
                f"metadata sha256_checksum must be a string, got {meta['sha256_checksum']!r}"
            )
    except (ValueError, KeyError, TypeError, AttributeError) as e:
        console.print(f"[bold red]Error:[/bold red] {path} is not a valid JSON pool: {e}")
        sys.exit(1)
    return reads, meta


def _open_output(path: str, mode: str) -> IO:
    """Open an output file, or exit with a one line error if it cannot be created."""
    try:
        return open(path, mode, encoding=None if "b" in mode else "utf-8")
    except OSError as e:
        console.print(f"[bold red]Error:[/bold red] cannot write {path}: {e.strerror or e}")
        sys.exit(1)


def _write_fasta(
    oligos: list[Oligo],
    path: str,
    total_chunks: int,
    chunk_size: int,
    rs_nsym: int,
    sha256_checksum: str,
) -> None:
    """Write oligos to a FASTA file whose headers record the codec parameters."""
    header_params = fasta_header_params(total_chunks, chunk_size, rs_nsym, sha256_checksum)
    with _open_output(path, "w") as f:
        for idx, oligo in enumerate(oligos):
            f.write(f">oligo_{idx:05d}_seed_{oligo.seed}{header_params}\n")
            f.write(f"{oligo.sequence}\n")


@click.group()
@click.version_option(version="0.1.0", prog_name="dna-codec")
def cli() -> None:
    """Molecular DNA Archival Storage Codec & Physical Constraint Verifier."""


@cli.command("encode")
@click.option(
    "-i", "--input", "input_path", required=True,
    type=click.Path(exists=True, dir_okay=False, allow_dash=True),
    help="Input data file path (or '-' for stdin)",
)
@click.option("-o", "--output", "output_path", required=True, help="Output destination (FASTA or JSON)")
@click.option("-f", "--format", "output_format", type=click.Choice(["fasta", "json"]), default="fasta", help="Output file format")
@click.option("-c", "--chunk-size", default=32, show_default=True, type=int, help="Payload chunk size in bytes")
@click.option("-r", "--redundancy", default=1.35, show_default=True, type=float, help="Fountain redundancy multiplier")
@click.option("--rs-nsym", default=4, show_default=True, type=int, help="Reed-Solomon parity symbol count")
@click.option("--max-homopolymer", default=3, show_default=True, type=int, help="Max permissible identical nucleotide run")
@click.option("--min-gc", default=40.0, show_default=True, type=float, help="Min GC percentage")
@click.option("--max-gc", default=60.0, show_default=True, type=float, help="Max GC percentage")
def encode_cmd(
    input_path: str,
    output_path: str,
    output_format: str,
    chunk_size: int,
    redundancy: float,
    rs_nsym: int,
    max_homopolymer: int,
    min_gc: float,
    max_gc: float,
) -> None:
    """Encode binary payload into a biochemically-constrained DNA oligonucleotide pool."""
    if input_path == "-":
        data = sys.stdin.buffer.read()
    else:
        with open(input_path, "rb") as f:
            data = f.read()

    if not data:
        console.print("[red]Error: Input data is empty.[/red]")
        sys.exit(1)

    t0 = time.perf_counter()
    try:
        codec = DNAStorageCodec(
            chunk_size=chunk_size,
            rs_nsym=rs_nsym,
            max_homopolymer=max_homopolymer,
            min_gc=min_gc,
            max_gc=max_gc,
        )
        oligos, metadata = codec.encode(data, redundancy=redundancy)
    except ValueError as e:
        console.print(f"[bold red]Encoding failed:[/bold red] {e}")
        sys.exit(1)
    elapsed = time.perf_counter() - t0

    # Calculate physical density metrics
    total_nucleotides = sum(len(o.sequence) for o in oligos)
    bits_per_nt = (len(data) * 8) / total_nucleotides if total_nucleotides > 0 else 0.0

    if output_format == "fasta":
        _write_fasta(
            oligos,
            output_path,
            total_chunks=metadata.total_chunks,
            chunk_size=metadata.chunk_size,
            rs_nsym=metadata.rs_nsym,
            sha256_checksum=metadata.sha256_checksum,
        )
    else:
        json_data = {
            "metadata": {
                "original_size_bytes": metadata.original_size_bytes,
                "sha256_checksum": metadata.sha256_checksum,
                "total_chunks": metadata.total_chunks,
                "chunk_size": metadata.chunk_size,
                "rs_nsym": metadata.rs_nsym,
                "oligo_count": metadata.oligo_count,
                "screening_efficiency": metadata.screening_efficiency,
                "average_gc_percent": metadata.average_gc_percent,
                "total_nucleotides": total_nucleotides,
                "physical_density_bits_per_nt": round(bits_per_nt, 4),
            },
            "oligos": [
                {
                    "seed": o.seed,
                    "sequence": o.sequence,
                    "length": len(o.sequence),
                }
                for o in oligos
            ],
        }
        with _open_output(output_path, "w") as f:
            json.dump(json_data, f, indent=2)

    table = Table(title="Molecular DNA Encoding Summary", border_style="cyan")
    table.add_column("Metric", style="bold white")
    table.add_column("Value", style="green")

    table.add_row("Original Data Size", f"{len(data):,} bytes")
    table.add_row("SHA-256 Checksum", metadata.sha256_checksum[:16] + "...")
    table.add_row("Source Chunks (K)", str(metadata.total_chunks))
    table.add_row("Chunk Size", f"{chunk_size} bytes")
    table.add_row("RS ECC Parity", f"{rs_nsym} bytes / oligo")
    table.add_row("Oligonucleotide Count", f"{len(oligos):,}")
    table.add_row("Total Synthesized Bases", f"{total_nucleotides:,} nt")
    table.add_row("Mean Oligo Length", f"{total_nucleotides // len(oligos) if oligos else 0} nt")
    table.add_row("Mean GC Content", f"{metadata.average_gc_percent:.2f}%")
    table.add_row("Biochemical Screen Pass Rate", f"{metadata.screening_efficiency:.1f}%")
    table.add_row("Information Density", f"{bits_per_nt:.3f} bits/nt")
    table.add_row("Encoding Latency", f"{elapsed * 1000:.1f} ms")

    console.print(table)
    console.print(f"[bold green]Successfully encoded to {output_path}[/bold green]")


@cli.command("decode")
@click.option(
    "-i", "--input", "input_path", required=True,
    type=click.Path(exists=True, dir_okay=False),
    help="Input reads path (FASTA, FASTQ or JSON pool)",
)
@click.option("-o", "--output", "output_path", required=True, help="Decoded binary file destination")
@click.option(
    "-c", "--chunk-size", default=None, type=int,
    help="Payload chunk size in bytes  [default: from JSON metadata or FASTA headers, else 32]",
)
@click.option(
    "--rs-nsym", default=None, type=int,
    help="Reed-Solomon parity symbol count  [default: from JSON metadata or FASTA headers, else 4]",
)
@click.option("-k", "--total-chunks", default=None, type=int, help="Optional expected source chunk count K")
def decode_cmd(
    input_path: str,
    output_path: str,
    chunk_size: int | None,
    rs_nsym: int | None,
    total_chunks: int | None,
) -> None:
    """Decode sequenced DNA reads back into the original bit-exact payload."""
    reads, meta = _read_pool(input_path)
    if total_chunks is None:
        total_chunks = meta.get("total_chunks")
    if chunk_size is None:
        chunk_size = meta.get("chunk_size")
    if rs_nsym is None:
        rs_nsym = meta.get("rs_nsym")
    expected_sha256: str | None = meta.get("sha256_checksum")

    if not reads:
        console.print("[red]Error: No DNA sequences found in input.[/red]")
        sys.exit(1)

    if chunk_size is None:
        chunk_size = 32
    if rs_nsym is None:
        rs_nsym = 4
    t0 = time.perf_counter()
    try:
        codec = DNAStorageCodec(chunk_size=chunk_size, rs_nsym=rs_nsym)
        # With the recorded checksum, decode only returns a payload that matches it.
        recovered = codec.decode(
            reads, total_chunks=total_chunks, expected_sha256=expected_sha256
        )
        elapsed = time.perf_counter() - t0
    except ValueError as e:
        console.print(f"[bold red]Error:[/bold red] {e}")
        sys.exit(1)

    with _open_output(output_path, "wb") as f:
        f.write(recovered)

    table = Table(title="Molecular DNA Decoding Verification", border_style="cyan")
    table.add_column("Property", style="bold white")
    table.add_column("Status / Value", style="green")

    table.add_row("Sequenced Reads Ingested", f"{len(reads):,}")
    table.add_row("Recovered Data Size", f"{len(recovered):,} bytes")
    table.add_row("Decoded Output Path", output_path)
    table.add_row("Decoding Latency", f"{elapsed * 1000:.1f} ms")
    table.add_row(
        "SHA-256 Checksum",
        "matches encoding metadata" if expected_sha256 else "not recorded in the input",
    )

    console.print(table)
    if expected_sha256:
        console.print("[bold green]Payload successfully recovered and verified![/bold green]")
    else:
        console.print("[bold green]Payload successfully recovered.[/bold green]")


@cli.command("simulate")
@click.option(
    "-i", "--input", "input_path", required=True,
    type=click.Path(exists=True, dir_okay=False),
    help="Input pristine oligos (FASTA, FASTQ or JSON pool)",
)
@click.option("-o", "--output", "output_path", required=True, help="Output degraded reads destination (FASTA)")
@click.option("--p-sub", default=0.005, show_default=True, type=click.FloatRange(0.0, 1.0), help="Base substitution error rate")
@click.option("--p-ins", default=0.001, show_default=True, type=click.FloatRange(0.0, 1.0), help="Base insertion error rate")
@click.option("--p-del", default=0.001, show_default=True, type=click.FloatRange(0.0, 1.0), help="Base deletion error rate")
@click.option("--p-drop", default=0.05, show_default=True, type=click.FloatRange(0.0, 1.0), help="Oligo dropout / decay probability")
@click.option("--seed", default=42, show_default=True, type=int, help="PRNG seed")
def simulate_cmd(
    input_path: str,
    output_path: str,
    p_sub: float,
    p_ins: float,
    p_del: float,
    p_drop: float,
    seed: int,
) -> None:
    """Simulate physical synthesis, PCR amplification, and sequencing channel degradation."""
    raw_reads, header_params = _read_pool(input_path)
    if not raw_reads:
        console.print("[red]Error: Input FASTA is empty.[/red]")
        sys.exit(1)

    oligos = [
        Oligo(seed=idx, payload_bytes=b"", parity_bytes=b"", sequence=seq)
        for idx, seq in enumerate(raw_reads)
    ]

    try:
        sim = NoisyChannelSimulator(
            p_sub=p_sub,
            p_ins=p_ins,
            p_del=p_del,
            p_drop=p_drop,
            seed=seed,
        )
    except ValueError as e:
        console.print(f"[bold red]Error:[/bold red] {e}")
        sys.exit(1)

    t0 = time.perf_counter()
    degraded_reads = sim.simulate(oligos)
    elapsed = time.perf_counter() - t0

    # Carry K, chunk size, parity count and checksum forward so `decode` can still
    # find them.
    param_suffix = "".join(
        f"_{key}_{header_params[name]}"
        for key, name in _HEADER_PARAM_NAMES.items()
        if name in header_params
    )
    if "sha256_checksum" in header_params:
        param_suffix += f"_S_{header_params['sha256_checksum']}"
    with _open_output(output_path, "w") as f:
        f.writelines(
            f">read_{idx:05d}_noisy{param_suffix}\n{read_seq}\n"
            for idx, read_seq in enumerate(degraded_reads)
        )

    table = Table(title="Stochastic Channel Simulation Results", border_style="magenta")
    table.add_column("Parameter", style="bold white")
    table.add_column("Value", style="yellow")

    table.add_row("Input Pristine Oligos", f"{len(oligos):,}")
    table.add_row("Output Sequenced Reads", f"{len(degraded_reads):,}")
    table.add_row("Oligo Dropout Rate", f"{(1 - len(degraded_reads)/len(oligos))*100:.2f}%")
    table.add_row("Per-Base Substitution Rate", f"{p_sub * 100:.2f}%")
    table.add_row("Per-Base Indel Rate", f"{(p_ins + p_del) * 100:.2f}%")
    table.add_row("Simulation Duration", f"{elapsed * 1000:.1f} ms")

    console.print(table)
    console.print(f"[bold green]Degraded reads written to {output_path}[/bold green]")


@cli.command("validate")
@click.option(
    "-i", "--input", "input_path", default=None,
    type=click.Path(exists=True, dir_okay=False),
    help="FASTA, FASTQ or JSON pool of sequences to audit",
)
@click.option("-s", "--sequence", default=None, help="Single DNA sequence string to audit")
@click.option("--max-homopolymer", default=3, show_default=True, type=int, help="Max homopolymer length")
@click.option("--min-gc", default=40.0, show_default=True, type=float, help="Min GC percentage")
@click.option("--max-gc", default=60.0, show_default=True, type=float, help="Max GC percentage")
@click.option(
    "--strict", is_flag=True, default=False,
    help="Exit with status 1 if any sequence violates a constraint",
)
def validate_cmd(
    input_path: str | None,
    sequence: str | None,
    max_homopolymer: int,
    min_gc: float,
    max_gc: float,
    strict: bool,
) -> None:
    """Audit oligonucleotides against physical synthesis constraints."""
    # The same limits the codec enforces: bounds that no sequence can meet would
    # fail every oligo, and a NaN bound would pass every one.
    if max_homopolymer < 1:
        raise click.BadParameter(
            f"must be at least 1, got {max_homopolymer}", param_hint="'--max-homopolymer'"
        )
    if not 0.0 <= min_gc <= 100.0:
        raise click.BadParameter(
            f"must be a percentage from 0 to 100, got {min_gc}", param_hint="'--min-gc'"
        )
    if not 0.0 <= max_gc <= 100.0:
        raise click.BadParameter(
            f"must be a percentage from 0 to 100, got {max_gc}", param_hint="'--max-gc'"
        )
    if min_gc > max_gc:
        raise click.BadParameter(
            f"{min_gc} is above --max-gc {max_gc}", param_hint="'--min-gc'"
        )
    seqs: list[str] = []
    if sequence:
        seqs.append(sequence.strip())
    elif input_path:
        seqs, _ = _read_pool(input_path)
        if not seqs:
            console.print("[red]Error: No DNA sequences found in input.[/red]")
            sys.exit(1)
    else:
        console.print("[red]Error: Provide either --input <fasta> or --sequence <dna>.[/red]")
        sys.exit(1)

    valid_count = 0
    total_count = len(seqs)

    for idx, seq in enumerate(seqs):
        report = validate_oligo_constraints(
            seq,
            max_homopolymer=max_homopolymer,
            min_gc=min_gc,
            max_gc=max_gc,
            check_hairpins=True,
        )
        if report.is_valid:
            valid_count += 1
        elif len(seqs) <= 10:
            console.print(f"[yellow]Oligo #{idx} Failed:[/yellow] {', '.join(report.violations)}")

    pass_rate = (valid_count / total_count) * 100.0 if total_count > 0 else 0.0
    console.print(
        Panel(
            f"Total Audited: [bold]{total_count}[/bold]\n"
            f"Compliant: [bold green]{valid_count}[/bold green]\n"
            f"Violations: [bold red]{total_count - valid_count}[/bold red]\n"
            f"Pass Rate: [bold cyan]{pass_rate:.1f}%[/bold cyan]",
            title="Biochemical Constraint Audit",
            border_style="cyan",
        )
    )
    if strict and valid_count < total_count:
        sys.exit(1)


@cli.command("benchmark")
@click.option("--sizes", default="128,512,2048", show_default=True, help="Comma-separated payload sizes in bytes")
@click.option("--redundancy", default=1.35, show_default=True, type=float, help="Fountain redundancy")
def benchmark_cmd(sizes: str, redundancy: float) -> None:
    """Benchmark end-to-end codec throughput, density, and noisy channel recovery."""
    try:
        size_list = [int(s.strip()) for s in sizes.split(",") if s.strip()]
    except ValueError:
        size_list = []
    if not size_list or any(size < 0 for size in size_list):
        raise click.BadParameter(
            f"expected comma-separated byte counts such as 128,512, got {sizes!r}",
            param_hint="'--sizes'",
        )
    if not (math.isfinite(redundancy) and redundancy >= 1.0):
        raise click.BadParameter(
            f"must be a finite number >= 1, got {redundancy}", param_hint="'--redundancy'"
        )

    table = Table(title="DNA Storage Codec Synthetic Benchmark", border_style="cyan")
    table.add_column("Size (Bytes)", justify="right")
    table.add_column("Oligos", justify="right")
    table.add_column("Screen Pass %", justify="right")
    table.add_column("Density (bits/nt)", justify="right")
    table.add_column("Enc Time (ms)", justify="right")
    table.add_column("Dec Time (ms)", justify="right")
    table.add_column("Recovered", justify="center")

    codec = DNAStorageCodec(chunk_size=32, rs_nsym=4)

    for size in size_list:
        payload = os.urandom(size)

        # Benchmark encode
        t0 = time.perf_counter()
        oligos, meta = codec.encode(payload, redundancy=redundancy)
        t_enc = (time.perf_counter() - t0) * 1000

        total_nt = sum(len(o.sequence) for o in oligos)
        density = (size * 8) / total_nt if total_nt > 0 else 0.0

        # Benchmark decode
        t1 = time.perf_counter()
        reads = [o.sequence for o in oligos]
        recovered = codec.decode(reads, total_chunks=meta.total_chunks)
        t_dec = (time.perf_counter() - t1) * 1000

        match = "[green]✓ Exact[/green]" if recovered == payload else "[red]✗ Mismatch[/red]"

        table.add_row(
            f"{size:,}",
            f"{len(oligos):,}",
            f"{meta.screening_efficiency:.1f}%",
            f"{density:.3f}",
            f"{t_enc:.1f}",
            f"{t_dec:.1f}",
            match,
        )

    console.print(table)


if __name__ == "__main__":
    cli()

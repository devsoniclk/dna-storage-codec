# dna-storage-codec

**High-Density Molecular DNA Archival Storage Codec with Robust Soliton Fountain Codes & Physical Synthesis Constraint Enforcement**

[![CI](https://github.com/devsoniclk/dna-storage-codec/actions/workflows/ci.yml/badge.svg)](https://github.com/devsoniclk/dna-storage-codec/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![Coverage](https://img.shields.io/badge/coverage-94%25-brightgreen.svg)](tests/)

---

## 1. Problem Statement

Global digital data creation exceeds the scaling limits of magnetic tape and flash silicon. Synthetic deoxyribonucleic acid (DNA) offers unprecedented physical information density (~1 exabyte/mm³) and stability across centuries without electrical power.

However, physical DNA synthesis (phosphoramidite or enzymatic) and high-throughput sequencing (Illumina, Oxford Nanopore) impose severe biochemical and stochastic physical channel constraints:

1. **Homopolymer Slippage**: Consecutive runs of identical nucleotides ($\ge 4\text{ nt}$) cause polymerase slippage during synthesis and optical/nanopore sensor dephasing, producing insertion/deletion (indel) bursts.
2. **GC Content Variance**: Extreme deviations from balanced GC ratios ($<40\%$ or $>60\%$) cause uneven thermal melting temperatures ($T_m$), PCR amplification bias, and secondary hairpin loop formation that block sequencers.
3. **Stochastic Pool Dropout**: Physical oligos in an archival pool experience non-uniform dissolution, pipetting loss, and stochastic sequencing sampling.

`dna-storage-codec` is a production-grade Python engine that solves these biochemical constraints using a two-tier error-resilient architecture combining outer rateless Luby Transform (LT) fountain codes with inner systematic Reed-Solomon error correction over $\text{GF}(2^8)$ and deterministic keystream payload whitening.

---

## 2. Architecture & Algorithmic Design

```mermaid
flowchart TD
    Raw[Binary Input Data] --> Frame[Length Framing & Chunk Partition]
    Frame --> Fountain[Outer Layer: LT Fountain Encoder\nRobust Soliton Degree Distribution]
    Fountain --> Scramble[Deterministic Seed-Derived Keystream Whitening]
    Scramble --> RS[Inner Layer: Reed-Solomon GF-2^8 ECC Encoder]
    RS --> Mapping[2-Bit Nucleotide Symbol Mapping\nA:00, C:01, G:10, T:11]
    Mapping --> Primers[Universal Primer Ligation\nIllumina TruSeq Fwd/Rev Primers]
    Primers --> Audit{Biochemical Constraint Gate\n- Homopolymers <= 3nt\n- GC Content: 40-60%\n- Stem-Loop Hairpins: None}
    Audit -- Violates Constraints --> Reject[Discard Droplet & Increment Seed]
    Reject --> Fountain
    Audit -- Compliant Oligo --> Pool[Synthesizable Oligo Pool FASTA]
    Pool --> Channel[Simulated Nanopore / Illumina Noisy Channel]
    Channel --> Disassemble[Primer Demux & RS ECC Decoder]
    Disassemble --> BeliefProp[Belief Propagation & GF-2 Gaussian Elimination]
    BeliefProp --> Reconstructed[Exact Verified Binary Data]
```

### Core Algorithmic Components

1. **Outer Fountain Code (LT Code)**: Partitions framed payloads into uniform chunks and generates rateless packets with degrees sampled from a Robust Soliton distribution $\mu(d) = \frac{\rho(d) + \tau(d)}{\beta}$. Provides rateless recovery under high packet dropout rates.
2. **Payload Whitening**: Scrambles raw byte sequences with a seed-derived PRNG keystream to prevent repetitive byte runs from translating into hazardous homopolymers.
3. **Inner Reed-Solomon Code ($\text{GF}(2^8)$)**: Appends systematic error-correction parity symbols to each packet, allowing single-oligo substitution recovery before fountain belief propagation.
4. **Biochemical Filter Gate**: Evaluates candidate oligonucleotides for homopolymer run length, GC window distribution, and reverse-complement stem-loop hairpin thermodynamics.
5. **Strand-Agnostic Read Parsing**: Sequencers report reads from either strand. A read that does not parse as written but carries a reverse-complemented primer is flipped and parsed again, so reverse strand reads count toward recovery.

---

## 3. Installation

```bash
# Clone repository
git clone https://github.com/devsoniclk/dna-storage-codec.git
cd dna-storage-codec

# Install with development dependencies using uv or pip
uv pip install -e ".[dev]"
# or
pip install -e ".[dev]"
```

---

## 4. Quick-Start Example

```python
from dna_storage_codec.codec import DNAStorageCodec

# Initialize codec with biochemical synthesis constraints
codec = DNAStorageCodec(
    chunk_size=32,
    rs_nsym=4,               # 4 parity bytes (corrects up to 2 corrupted bytes per oligo)
    max_homopolymer=3,       # Maximum allowed consecutive identical bases
    min_gc=40.0,             # Minimum GC ratio (40%)
    max_gc=60.0,             # Maximum GC ratio (60%)
    check_hairpins=True,     # Filter secondary stem-loop structures
)

data = b"Autonomous deep tech molecular archival payload."

# Encode into physical oligonucleotide sequences
encoded_pool = codec.encode(data, redundancy=1.5)
print(f"Generated {len(encoded_pool.oligos)} compliant oligonucleotides.")
print(f"Screening efficiency: {encoded_pool.metadata.screening_efficiency:.1f}%")

# Export to FASTA format for oligonucleotide synthesis
fasta_output = encoded_pool.to_fasta()

# Decode sequenced reads back to identical original data
sequenced_reads = [oligo.sequence for oligo in encoded_pool.oligos]
recovered_data = codec.decode(sequenced_reads, total_chunks=encoded_pool.metadata.total_chunks)

assert recovered_data == data
print("Decoding successful! Exact payload recovered.")
```

---

## 5. CLI Usage

The package provides a command-line interface `dna-codec`:

```bash
# Encode a file into FASTA format (redundancy must cover the reads the channel
# below destroys through dropout and indels, roughly 40 to 50 percent here)
dna-codec encode -i document.pdf -o pool.fasta --redundancy 2.5 --chunk-size 32

# Simulate noisy physical channel (substitution errors, dropouts)
dna-codec simulate -i pool.fasta -o sequenced_reads.fasta --p-sub 0.005 --p-drop 0.15

# Audit and validate biochemical constraints on a FASTA file
dna-codec validate -i pool.fasta

# Decode sequenced reads back to the original file
dna-codec decode -i sequenced_reads.fasta -o recovered_document.pdf

# Run synthetic performance and density benchmark
dna-codec benchmark --sizes 128,512,2048 --redundancy 1.4
```

Encoded pools record what decoding needs: FASTA headers end with `_K_<chunks>_C_<chunk size>_R_<parity bytes>_S_<SHA-256 of the input>` (for example `>oligo_00000_seed_1_K_17_C_32_R_4_S_9f86d0...`, with all 64 hex digits), `simulate` copies these fields into the read headers, and JSON pools keep them in `metadata`. `decode` reads them, so a pool encoded with a non default `--chunk-size` or `--rs-nsym` decodes without repeating those options, and it refuses to write output whose SHA-256 does not match. Because a badly damaged read is now and then miscorrected by Reed-Solomon into a valid looking droplet that spoils one decode, a mismatch first makes `decode` try the reads again in a few other orders; `DNAStorageCodec.decode(..., expected_sha256=metadata.sha256_checksum)` does the same from Python. Options passed on the command line take precedence. `decode`, `simulate` and `validate` accept a FASTA file, a FASTQ file as sequencers write it (the same header fields are read from its `@` lines), or a JSON pool written by `encode -f json`, each recognised by its content rather than its file extension.

By default `validate` exits with status 0 and only reports violations. Add `--strict` to exit with status 1 when any sequence fails a constraint, for example to gate a pool in a script or CI job before ordering synthesis.

---

## 6. Competitive Comparison

| Feature | dna-storage-codec | Academic Scripts (e.g. DNA Fountain) | Generic Erasure Tools |
| :--- | :---: | :---: | :---: |
| **Two-Tier Codec (LT + RS)** | ✓ | — | — |
| **GF(2^8) Galois Field Math** | ✓ | — | ✓ |
| **Biochemical Constraint Gate** | ✓ | ✓ | — |
| **Hairpin Stem-Loop Detection** | ✓ | — | — |
| **Noisy Nanopore Simulation** | ✓ | — | — |
| **Fast CLI & Rich Diagnostics** | ✓ | — | — |
| **Type-Safe Modern Python** | ✓ | — | — |
| **Automated Test Coverage** | ✓ (94%) | — | — |

---

## 7. Development & Testing

```bash
# Run pytest with code coverage
uv run pytest -v

# Run code formatting and linting
uv run ruff check .
```

---

## 8. License

Released under the [MIT License](LICENSE). Copyright © 2026 Lakshitha Dananjaya.

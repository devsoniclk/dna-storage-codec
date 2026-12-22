"""End-to-end molecular DNA storage codec orchestrating fountain and Reed-Solomon layers."""

from __future__ import annotations

import hashlib
import math
import random
from dataclasses import dataclass

from pydantic import BaseModel, Field

from dna_storage_codec.biochemical import (
    DEFAULT_FWD_PRIMER,
    DEFAULT_REV_PRIMER,
    validate_oligo_constraints,
)
from dna_storage_codec.fountain import FountainDecoder, FountainEncoder
from dna_storage_codec.oligo import Oligo, assemble_oligo, disassemble_read


def fasta_header_params(
    total_chunks: int, chunk_size: int, rs_nsym: int, sha256_checksum: str | None = None
) -> str:
    """Header suffix recording what decoding needs: K, chunk size and parity count.

    With ``sha256_checksum`` it also records the payload digest, so a decoder can
    tell a corrupted recovery from a good one.
    """
    params = f"_K_{total_chunks}_C_{chunk_size}_R_{rs_nsym}"
    if sha256_checksum is not None:
        params += f"_S_{sha256_checksum}"
    return params


class FramingError(ValueError):
    """The decoded chunks do not hold a correctly framed payload."""


class CodecMetadata(BaseModel):
    """Archival metadata tracking encoding efficiency and physical oligo metrics."""

    original_size_bytes: int
    sha256_checksum: str
    total_chunks: int
    chunk_size: int
    rs_nsym: int
    oligo_count: int
    screening_efficiency: float = Field(
        description="Percentage of candidate droplets that satisfied biochemical constraints"
    )
    average_gc_percent: float


@dataclass
class EncodedPool:
    """Encapsulates generated oligonucleotides and corresponding archival metadata."""

    oligos: list[Oligo]
    metadata: CodecMetadata

    def __iter__(self):
        """Enable tuple-unpacking (oligos, metadata = codec.encode(...))."""
        return iter((self.oligos, self.metadata))

    def to_fasta(self) -> str:
        """Export oligo pool to FASTA format."""
        lines = []
        for idx, oligo in enumerate(self.oligos):
            params = fasta_header_params(
                self.metadata.total_chunks,
                self.metadata.chunk_size,
                self.metadata.rs_nsym,
                self.metadata.sha256_checksum,
            )
            lines.append(f">oligo_{idx:05d}_seed_{oligo.seed}{params}")
            lines.append(oligo.sequence)
        return "\n".join(lines)


class DNAStorageCodec:
    """End-to-end molecular DNA archival storage encoder and decoder."""

    # Each oligo carries a 4-byte seed header ahead of the payload, and a
    # Reed-Solomon codeword over GF(2^8) can be at most 255 bytes long.
    SEED_HEADER_BYTES = 4
    MAX_RS_CODEWORD_BYTES = 255
    MAX_SEED = 2 ** (8 * SEED_HEADER_BYTES) - 1

    def __init__(
        self,
        chunk_size: int = 32,
        rs_nsym: int = 4,
        max_homopolymer: int = 3,
        min_gc: float = 40.0,
        max_gc: float = 60.0,
        check_hairpins: bool = True,
        min_stem: int = 6,
        max_loop: int = 8,
        fwd_primer: str = DEFAULT_FWD_PRIMER,
        rev_primer: str = DEFAULT_REV_PRIMER,
    ) -> None:
        if chunk_size < 1:
            raise ValueError(f"chunk_size must be at least 1, got {chunk_size}")
        if rs_nsym < 0:
            raise ValueError(f"rs_nsym must not be negative, got {rs_nsym}")
        codeword_len = self.SEED_HEADER_BYTES + chunk_size + rs_nsym
        if codeword_len > self.MAX_RS_CODEWORD_BYTES:
            raise ValueError(
                f"Reed-Solomon codeword of {codeword_len} bytes (4 seed + {chunk_size} "
                f"payload + {rs_nsym} parity) exceeds the GF(2^8) limit of "
                f"{self.MAX_RS_CODEWORD_BYTES} bytes"
            )
        if max_homopolymer < 1:
            raise ValueError(f"max_homopolymer must be at least 1, got {max_homopolymer}")
        if not 0.0 <= min_gc <= max_gc <= 100.0:
            raise ValueError(
                f"GC bounds must satisfy 0 <= min_gc <= max_gc <= 100, got {min_gc}..{max_gc}"
            )
        self.chunk_size = chunk_size
        self.rs_nsym = rs_nsym
        self.max_homopolymer = max_homopolymer
        self.min_gc = min_gc
        self.max_gc = max_gc
        self.check_hairpins = check_hairpins
        self.min_stem = min_stem
        self.max_loop = max_loop
        self.fwd_primer = fwd_primer
        self.rev_primer = rev_primer

    def encode(
        self,
        data: bytes,
        redundancy: float = 1.30,
        start_seed: int = 1,
        max_consecutive_rejections: int = 10_000,
    ) -> EncodedPool:
        """Encode binary data into a biochemically-compliant pool of oligonucleotides.

        Raises ``ValueError`` if ``max_consecutive_rejections`` candidate droplets in a
        row fail the biochemical screen, which means the constraints (together with
        the primers) are effectively unsatisfiable and encoding would never finish.
        Also raises ``ValueError`` for a ``redundancy`` that is not a finite number
        of at least 1, or when the seeds would leave the 32-bit seed header.
        """
        if not (math.isfinite(redundancy) and redundancy >= 1.0):
            raise ValueError(f"redundancy must be a finite number >= 1, got {redundancy}")
        if not 0 <= start_seed <= self.MAX_SEED:
            raise ValueError(
                f"start_seed must be between 0 and {self.MAX_SEED} to fit the "
                f"{self.SEED_HEADER_BYTES}-byte seed header, got {start_seed}"
            )
        if max_consecutive_rejections < 1:
            raise ValueError(
                f"max_consecutive_rejections must be at least 1, got {max_consecutive_rejections}"
            )
        data_len = len(data)
        checksum = hashlib.sha256(data).hexdigest()

        # Frame data with 4-byte big-endian length prefix
        framed_data = data_len.to_bytes(4, byteorder="big") + data

        # Partition into chunks of chunk_size
        chunks: list[bytes] = []
        offset = 0
        while offset < len(framed_data):
            chunk = framed_data[offset : offset + self.chunk_size]
            if len(chunk) < self.chunk_size:
                # Zero-pad final chunk
                chunk = chunk + b"\x00" * (self.chunk_size - len(chunk))
            chunks.append(chunk)
            offset += self.chunk_size

        K = len(chunks)
        target_oligos = max(K, math.ceil(K * redundancy))

        encoder = FountainEncoder(chunks)
        oligos: list[Oligo] = []
        tested_seeds = 0
        consecutive_rejections = 0
        current_seed = start_seed

        total_gc = 0.0
        verification_decoder = FountainDecoder(K=K, chunk_size=self.chunk_size)

        # Screen droplets against biochemical constraints and ensure pool completeness
        while len(oligos) < target_oligos or not verification_decoder.is_complete:
            if current_seed > self.MAX_SEED:
                raise ValueError(
                    f"Ran out of seeds: every seed from {start_seed} to {self.MAX_SEED} was "
                    f"used before the pool could decode; use a lower start_seed"
                )
            tested_seeds += 1
            droplet = encoder.generate_droplet(current_seed)
            current_seed += 1

            candidate_oligo = assemble_oligo(
                droplet,
                rs_nsym=self.rs_nsym,
                fwd_primer=self.fwd_primer,
                rev_primer=self.rev_primer,
            )

            # Audit biochemical constraints
            audit = validate_oligo_constraints(
                candidate_oligo.sequence,
                max_homopolymer=self.max_homopolymer,
                min_gc=self.min_gc,
                max_gc=self.max_gc,
                check_hairpins=self.check_hairpins,
                min_stem=self.min_stem,
                max_loop=self.max_loop,
            )

            if audit.is_valid:
                consecutive_rejections = 0
                oligos.append(candidate_oligo)
                verification_decoder.add_droplet(droplet)
                total_gc += audit.gc_percent
                if len(oligos) >= target_oligos and verification_decoder.is_complete:
                    break
            else:
                consecutive_rejections += 1
                if consecutive_rejections >= max_consecutive_rejections:
                    raise ValueError(
                        f"No candidate oligo passed the biochemical screen in "
                        f"{consecutive_rejections} consecutive attempts; the constraints "
                        f"are likely unsatisfiable. Last violations: "
                        f"{'; '.join(audit.violations)}"
                    )

        screening_efficiency = (
            (len(oligos) / tested_seeds) * 100.0 if tested_seeds > 0 else 0.0
        )
        avg_gc = total_gc / len(oligos) if oligos else 0.0

        metadata = CodecMetadata(
            original_size_bytes=data_len,
            sha256_checksum=checksum,
            total_chunks=K,
            chunk_size=self.chunk_size,
            rs_nsym=self.rs_nsym,
            oligo_count=len(oligos),
            screening_efficiency=screening_efficiency,
            average_gc_percent=avg_gc,
        )

        return EncodedPool(oligos=oligos, metadata=metadata)

    # Extra read orders tried when a decode does not match the expected checksum.
    CHECKSUM_RETRIES = 8

    def decode(
        self,
        reads: list[str],
        total_chunks: int | None = None,
        expected_sha256: str | None = None,
    ) -> bytes:
        """Decode a list of sequenced DNA reads back into the original binary data.

        ``total_chunks`` is the source chunk count K reported in the encoding
        metadata. It is required: the oligos do not carry it, and decoding with
        the wrong K regenerates the wrong fountain equations.

        ``expected_sha256`` is the ``sha256_checksum`` from the encoding metadata.
        When given, only a payload with that digest is returned. A badly damaged
        read is occasionally "corrected" by Reed-Solomon into a wrong but valid
        codeword that corrupts the decode, so on a mismatch the reads are decoded
        again in up to ``CHECKSUM_RETRIES`` other fixed orders, which builds the
        solution from a different subset of them. ``ValueError`` is raised if none
        of them matches.
        """
        if total_chunks is None:
            raise ValueError(
                "total_chunks is required: the source chunk count K is not stored in the "
                "oligos. Pass metadata.total_chunks from encoding (the _K_ field of the "
                "FASTA headers written by the CLI)."
            )
        if total_chunks < 1:
            raise ValueError(f"total_chunks must be at least 1, got {total_chunks}")
        reads = list(reads)
        if total_chunks > len(reads):
            # Every read yields at most one fountain equation, so fewer than K reads
            # can never resolve K chunks. Checking first also keeps a bogus K (for
            # example from a damaged FASTA header) from sizing the decoder's tables.
            raise ValueError(
                f"Decoding failed: {total_chunks} source chunks need at least "
                f"{total_chunks} reads, but only {len(reads)} were given."
            )
        if expected_sha256 is None:
            return self._decode_once(reads, total_chunks)

        # Whether the fountain equations reach full rank does not depend on the
        # read order, so a decode that runs out of reads is not retried.
        for attempt in range(self.CHECKSUM_RETRIES + 1):
            order = reads
            if attempt:
                order = list(reads)
                random.Random(attempt).shuffle(order)
            try:
                payload = self._decode_once(order, total_chunks)
            except FramingError:
                continue
            if hashlib.sha256(payload).hexdigest() == expected_sha256:
                return payload
        raise ValueError(
            f"Decoding failed: SHA-256 checksum mismatch, no payload matching "
            f"{expected_sha256[:16]}... was recovered in {self.CHECKSUM_RETRIES + 1} "
            "read orders."
        )

    def _decode_once(self, reads: list[str], total_chunks: int) -> bytes:
        """Decode the reads once, feeding them to the fountain decoder in the given order."""
        decoder = FountainDecoder(K=total_chunks, chunk_size=self.chunk_size)

        for read in reads:
            droplet = disassemble_read(
                read,
                chunk_size=self.chunk_size,
                rs_nsym=self.rs_nsym,
                fwd_primer=self.fwd_primer,
                rev_primer=self.rev_primer,
            )
            if droplet is not None:
                decoder.add_droplet(droplet)
                if decoder.is_complete:
                    break

        if not decoder.is_complete:
            raise ValueError(
                f"Decoding failed: recovered {len(decoder.resolved_chunks)}/{decoder.K} chunks. "
                "More sequenced reads needed."
            )

        raw_reconstructed = decoder.reconstruct()
        if len(raw_reconstructed) < 4:
            raise FramingError("Reconstructed payload is too short to contain length framing")

        original_size = int.from_bytes(raw_reconstructed[:4], byteorder="big")
        # Encoding pads the framed payload with zeros up to exactly K chunks, so a
        # correct decode needs every one of the K chunks and nothing but zeros after
        # the payload. Anything else means the wrong K or a corrupted pool.
        framed_size = 4 + original_size
        expected_chunks = max(1, math.ceil(framed_size / self.chunk_size))
        if expected_chunks != decoder.K or any(raw_reconstructed[framed_size:]):
            raise FramingError(
                f"Decoded length framing ({original_size} bytes) is inconsistent with "
                f"{decoder.K} chunks of {self.chunk_size} bytes; check total_chunks "
                "and chunk_size."
            )
        payload = raw_reconstructed[4:framed_size]

        return payload

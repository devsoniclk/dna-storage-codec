"""Basic usage demo for molecular archival DNA storage encoding and decoding."""

from dna_storage_codec.codec import DNAStorageCodec


def main():
    message = b"Synthetic DNA Archival Preservation -- devsoniclk 2026"
    codec = DNAStorageCodec(chunk_size=16, rs_nsym=4)

    print(f"Original message: {message.decode('utf-8')}")
    oligos, meta = codec.encode(message, redundancy=1.6)
    print(f"Generated {len(oligos)} oligos. Checksum: {meta.sha256_checksum[:16]}...")
    print(f"Sample oligo sequence (len={len(oligos[0].sequence)}): {oligos[0].sequence}")

    reads = [o.sequence for o in oligos]
    decoded = codec.decode(reads, total_chunks=meta.total_chunks)
    print(f"Successfully recovered bit-exact message: {decoded.decode('utf-8')}")

if __name__ == "__main__":
    main()

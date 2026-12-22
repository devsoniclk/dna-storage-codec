"""Performance benchmark script for dna-storage-codec."""

import os
import time

from dna_storage_codec.codec import DNAStorageCodec


def benchmark_roundtrip():
    payload_size = 1024
    data = os.urandom(payload_size)
    codec = DNAStorageCodec(chunk_size=32, rs_nsym=4)

    t0 = time.perf_counter()
    oligos, meta = codec.encode(data, redundancy=1.5)
    enc_time = time.perf_counter() - t0

    reads = [o.sequence for o in oligos]
    t1 = time.perf_counter()
    recovered = codec.decode(reads, total_chunks=meta.total_chunks)
    dec_time = time.perf_counter() - t1

    assert recovered == data
    print(f"Encoded {payload_size} bytes in {enc_time:.4f}s ({payload_size / enc_time / 1024:.2f} KB/s)")
    print(f"Decoded {len(reads)} reads in {dec_time:.4f}s ({payload_size / dec_time / 1024:.2f} KB/s)")
    print(f"Efficiency: {meta.screening_efficiency:.1f}%, Total Oligos: {len(oligos)}")

if __name__ == "__main__":
    benchmark_roundtrip()

#!/usr/bin/env python3
"""Partition one MinIO SRA object and lazily read one chunk in a single process."""

import argparse
from pathlib import Path
import sys
import time

from workloads import cloud_object, trace_sra_spots

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("uri", help="SRA object, for example s3://sras2/SRR32296234")
    parser.add_argument("--endpoint", required=True, help="MinIO S3 API endpoint")
    parser.add_argument("--region", default="us-east-1")
    parser.add_argument("--metadata-bucket", help="Defaults to the data bucket name plus .meta")
    parser.add_argument("--chunks", type=int, default=8, help="Number of partitions")
    parser.add_argument("--chunk", type=int, default=0, help="Zero-based partition to read")
    parser.add_argument("--max-spots", type=int, help="Stop consuming the chunk after this many spots")
    args = parser.parse_args()
    if args.chunks < 1 or args.chunk < 0 or (args.max_spots is not None and args.max_spots < 1):
        parser.error("--chunks and --max-spots must be positive, and --chunk must be nonnegative")

    from dataplug.formats.genomics.sra.experimental import partition_chunks_strategy

    obj = cloud_object(
        {"format": "sra", "uri": args.uri, "metadata_bucket": args.metadata_bucket},
        {
            "endpoint_url": args.endpoint,
            "region_name": args.region,
            "botocore_config_kwargs": {"s3": {"addressing_style": "path"}},
        },
    )
    print("Preparing SRA metadata; existing metadata will be reused", flush=True)
    obj.preprocess()
    chunks = obj.partition(partition_chunks_strategy, num_chunks=args.chunks)
    if args.chunk >= len(chunks):
        parser.error(f"--chunk {args.chunk} is outside the {len(chunks)} available partitions")

    print(f"Reading chunk {args.chunk} of {len(chunks)}", flush=True)
    start = time.perf_counter()
    spots = records = 0
    data_slice = chunks[args.chunk]
    groups = data_slice.lazy_get(split=False)
    try:
        for reads in trace_sra_spots(data_slice, groups):
            spots += 1
            records += len(reads)
            if args.max_spots is not None and spots >= args.max_spots:
                break
    finally:
        groups.close()
    print(f"Decoded {spots:,} spots and {records:,} FASTQ records in {time.perf_counter() - start:.1f}s")


if __name__ == "__main__":
    main()

"""DataPlug and fastq-dump adapters for the scalability benchmark."""

import hashlib
import itertools
import os
import subprocess
import tempfile
import time
from dataclasses import dataclass
from urllib.parse import quote

FORMATS = {"sra", "mgb", "fastq.gz"}
CHECKSUM_MODULUS = 1 << 128


def balanced_ranges(total, chunks):
    """Cover [0, total) with nonempty, nearly equal ranges."""
    chunks = min(total, chunks)
    return [(i * total // chunks, (i + 1) * total // chunks) for i in range(chunks)]


def cloud_object(entry, config):
    from dataplug import CloudObject

    if entry["format"] == "sra":
        from dataplug.formats.genomics.sra.experimental import SRA as data_format
    elif entry["format"] == "mgb":
        from dataplug.formats.genomics.mgb.stable import MGB as data_format
    else:
        from dataplug.formats.genomics.fastq import FASTQGZip as data_format

    config = dict(config)
    if "credentials" not in config and "role_arn" not in config:
        # The DataPlug storage proxy would otherwise contact STS on MinIO.
        credentials = {}
        for env, key in (
            ("AWS_ACCESS_KEY_ID", "AccessKeyId"),
            ("AWS_SECRET_ACCESS_KEY", "SecretAccessKey"),
            ("AWS_SESSION_TOKEN", "SessionToken"),
        ):
            if os.environ.get(env):
                credentials[key] = os.environ[env]
        if {"AccessKeyId", "SecretAccessKey"} <= credentials.keys():
            config["credentials"] = credentials

    return CloudObject.from_s3(
        data_format, entry["uri"], metadata_bucket=entry.get("metadata_bucket"), s3_config=config
    )


def available_units(obj, data_format):
    units = int(obj.get_attribute("total_lines"))
    if data_format == "fastq.gz":
        units, remainder = divmod(units, 4)
        if remainder:
            raise ValueError("FASTQ.gz index line count is not divisible by four")
    return units


def dataplug_slices(obj, data_format, total, chunks):
    ranges = balanced_ranges(total, chunks)
    if data_format == "sra":
        from dataplug.formats.genomics.sra.experimental import Mapping, generate_slices

        slices = generate_slices(Mapping.from_cloud_object(obj), ranges)
    elif data_format == "mgb":
        from dataplug.formats.genomics.mgb.stable import Mapping, generate_slices

        slices = generate_slices(Mapping.from_cloud_object(obj), ranges)
    else:
        from dataplug.formats.compressed.gzipped import GZipTextSlice, _get_ranges_from_line_pairs

        # The index expects one-based line numbers and an exclusive end.
        line_ranges = [(4 * start + 1, 4 * end + 1) for start, end in ranges]
        byte_ranges = _get_ranges_from_line_pairs(obj, line_ranges)
        slices = [GZipTextSlice(*lines, *offsets) for lines, offsets in zip(line_ranges, byte_ranges, strict=True)]

    # Workers attach their own CloudObject so they have independent S3 clients.
    return list(zip(slices, (end - start for start, end in ranges), strict=True))


@dataclass
class Output:
    records: int = 0
    bases: int = 0
    checksum: int = 0

    def add(self, other):
        self.records += other.records
        self.bases += other.bases
        self.checksum = (self.checksum + other.checksum) % CHECKSUM_MODULUS


def consume(lines, checksum=False):
    """Validate four-line FASTQ and optionally fingerprint the sequence/quality multiset."""
    output = Output()
    lines = iter(lines)
    for header in lines:
        tail = [line.rstrip(b"\r\n") for line in itertools.islice(lines, 3)]
        if len(tail) != 3:
            raise ValueError("Truncated FASTQ record")
        sequence, separator, quality = tail
        if not header.startswith(b"@") or not separator.startswith(b"+") or len(sequence) != len(quality):
            raise ValueError(f"Malformed FASTQ record at slice record {output.records + 1}")
        output.records += 1
        output.bases += len(sequence)
        if checksum:
            digest = hashlib.blake2b(sequence + b"\n" + quality, digest_size=16).digest()
            output.checksum += int.from_bytes(digest, "big")
    output.checksum %= CHECKSUM_MODULUS
    return output


_worker_object = None


def init_dataplug(entry, config):
    global _worker_object
    _worker_object = cloud_object(entry, config)


def trace_sra_spots(data_slice, groups):
    start = time.perf_counter()
    label = f"SRA spots {data_slice.start + 1}–{data_slice.end} pid={os.getpid()}"
    total = data_slice.end - data_slice.start
    ranges = [*data_slice.mmaps, *data_slice.preads]
    planned_bytes = sum(right - left for left, right in ranges)
    print(f"{label} starting, {len(ranges)} planned ranges, {planned_bytes:,} planned bytes", flush=True)
    next_report = start + 30
    for completed, group in enumerate(groups, 1):
        if completed == 1:
            print(f"{label} first spot after {time.perf_counter() - start:.1f}s", flush=True)
        if completed % 4096 == 0:
            now = time.perf_counter()
            if now >= next_report:
                print(f"{label} decoded {completed:,}/{total:,} spots after {now - start:.0f}s", flush=True)
                next_report = now + 30
        yield group


def read_dataplug(task, data_format, split, checksum, trace_sra=False):
    data_slice, units = task
    data_slice.cloud_object = _worker_object
    if data_format == "fastq.gz":
        lines = (line.encode("utf-8") for line in data_slice.iter_lines())
    else:
        groups = data_slice.lazy_get(split=split) if data_format == "sra" else data_slice.lazy_get(threads=1)
        if data_format == "sra" and trace_sra:
            groups = trace_sra_spots(data_slice, groups)
        lines = (line for group in groups for record in group for line in record.encode("utf-8").split(b"\n")[:-1])
    output = consume(lines, checksum)
    if not (data_format == "sra" and split) and output.records != units:
        raise ValueError(f"DataPlug slice returned {output.records} records, expected {units}")
    return output


def fastq_dump_url(entry, config):
    """Use an explicit baseline URL or derive a path-style MinIO object URL."""
    override = entry["fastq_dump"].get("url")
    if override:
        url = os.path.expandvars(override)
    else:
        endpoint = config.get("endpoint_url", "").rstrip("/")
        object_path = entry["uri"].removeprefix("s3://")
        url = f"{endpoint}/{quote(object_path, safe='/')}"
    if not url.startswith(("http://", "https://")):
        raise ValueError("fastq-dump requires an HTTP(S) MinIO endpoint or an explicit fastq_dump.url")
    return url


def read_fastq_dump(bounds, executable, url, flags, checksum):
    start, end = bounds
    command = [executable, *flags, "-Z", "-N", str(start + 1), "-X", str(end), url]
    # Store stderr outside a pipe so verbose toolkit output cannot block stdout.
    with tempfile.TemporaryFile() as stderr, subprocess.Popen(
        command, stdout=subprocess.PIPE, stderr=stderr
    ) as process:
        try:
            output = consume(process.stdout, checksum)
        except BaseException:
            process.kill()
            raise
        if process.wait():
            # Toolkit diagnostics can contain signed URLs.
            raise RuntimeError(f"fastq-dump exited {process.returncode} for spots {start + 1}–{end}")
    return output

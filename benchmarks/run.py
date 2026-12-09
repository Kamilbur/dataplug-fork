#!/usr/bin/env python3
"""Run one manifest object per allocation, with one JSONL result per trial."""

import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, wait
from datetime import datetime, timezone
import fcntl
from functools import partial
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import random
import re
import shutil
import socket
import subprocess
import sys
import time

from workloads import (
    FORMATS, Output, available_units, balanced_ranges, cloud_object, dataplug_slices,
    fastq_dump_url, init_dataplug, read_dataplug, read_fastq_dump,
)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
DEFAULT_WORKERS = ",".join(str(2**power) for power in range(9))


def positive(value):
    number = int(value)
    if number < 1:
        raise ValueError(f"Expected a positive integer, got {value}")
    return number


def load_manifest(path):
    manifest = json.loads(path.read_text())
    objects = manifest["objects"]
    if not objects:
        raise ValueError("Manifest must contain at least one object")
    seen = set()
    for entry in objects:
        name = entry["id"]
        if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]*", name) or name in seen:
            raise ValueError(f"Invalid or duplicate object ID: {name}")
        seen.add(name)
        if entry["format"] not in FORMATS or not entry["uri"].startswith("s3://"):
            raise ValueError(f"{name}: expected an explicit supported format and s3:// URI")
        if "fastq_dump" in entry and entry["format"] != "sra":
            raise ValueError(f"{name}: fastq-dump requires an SRA object")
        for field in ("limit", "expected_records"):
            if field in entry:
                positive(entry[field])
        if "spots" in entry.get("fastq_dump", {}):
            positive(entry["fastq_dump"]["spots"])
    return manifest


def run_trial(entry, config, obj, method, units, workers, args, metrics):
    data_format = entry["format"]
    split = entry.get("sra_split", False)
    start = time.perf_counter()
    if method == "dataplug":
        chunks = workers if args.chunks == "workers" else positive(args.chunks)
        tasks = dataplug_slices(obj, data_format, units, chunks)
        execute = partial(
            read_dataplug, data_format=data_format, split=split,
            checksum=args.checksum, trace_sra=args.trace_sra,
        )
        executor = partial(
            ProcessPoolExecutor,
            mp_context=multiprocessing.get_context("spawn"),
            initializer=init_dataplug,
            initargs=(entry, config),
        )
    else:
        baseline = entry["fastq_dump"]
        url = fastq_dump_url(entry, config)
        chunks = workers if args.dump_chunks == "workers" else positive(args.dump_chunks)
        tasks = balanced_ranges(units, chunks)
        execute = partial(
            read_fastq_dump,
            executable=args.fastq_dump,
            url=url,
            flags=baseline.get("flags", []),
            checksum=args.checksum,
        )
        executor = ThreadPoolExecutor

    metrics["partition_seconds"] = time.perf_counter() - start
    metrics["chunks"] = len(tasks)
    metrics["active_workers"] = min(workers, len(tasks))
    output = Output()
    start = time.perf_counter()
    next_report = start + 30
    with executor(max_workers=metrics["active_workers"]) as pool:
        pending = {pool.submit(execute, task) for task in tasks}
        while pending:
            done, pending = wait(
                pending, timeout=max(0, next_report - time.perf_counter()), return_when=FIRST_COMPLETED
            )
            for future in done:
                output.add(future.result())
            now = time.perf_counter()
            if now >= next_report and pending:
                print(
                    f"{entry['id']} {method} workers={workers} repeat={metrics['repeat']} "
                    f"{len(tasks) - len(pending)}/{len(tasks)} chunks complete after {now - start:.0f}s",
                    flush=True,
                )
                next_report = now + 30
    metrics["scan_seconds"] = time.perf_counter() - start
    metrics["records"] = output.records
    metrics["bases"] = output.bases
    metrics["checksum"] = f"{output.checksum:032x}" if args.checksum else None
    expected = entry.get("expected_records")
    if expected is None and (data_format != "sra" or not split):
        expected = units
    if output.records == 0 or (expected is not None and output.records != int(expected)):
        raise ValueError(f"Got {output.records} records, expected {expected or 'a nonempty result'}")


def prepare(entry, config, metadata, metrics):
    start = time.perf_counter()
    obj = cloud_object(entry, config)
    metrics["size_bytes"] = obj.size
    ready = obj.is_preprocessed()
    if not ready and metadata == "require":
        raise RuntimeError("Preprocessing metadata is missing")
    # Slurm can interrupt preprocessing between writing the index and its attributes.
    force = metadata == "force" or (metadata == "reuse" and ready and obj.attributes is None)
    metrics["reused_metadata"] = ready and not force
    if not metrics["reused_metadata"]:
        options = dict(entry.get("preprocess_args", {}))
        if entry["format"] == "mgb":
            options.setdefault("map_workers", 1)
        obj.preprocess(force=force, extra_args=options)
    metrics["prepare_seconds"] = time.perf_counter() - start
    import dataplug

    metrics["dataplug_path"] = str(Path(dataplug.__file__).resolve())
    return obj


def write_result(stream, common, row):
    stream.write((json.dumps({**common, **row}) + "\n").encode("utf-8"))
    stream.flush()
    os.fsync(stream.fileno())
    label = row.get("method", row["phase"])
    print(f"{common['id']} {label} workers={row.get('workers', '-')} {row['status']}", flush=True)


def read_checkpoint(stream, run_id):
    """Read durable rows and discard an incomplete final write."""
    stream.seek(0)
    rows = []
    offset = 0
    for line in stream:
        if not line.endswith(b"\n"):
            stream.truncate(offset)
            break
        row = json.loads(line)
        if row.get("run_id") != run_id:
            raise ValueError("Existing results use a different benchmark configuration or revision. Use a new output directory.")
        rows.append(row)
        offset += len(line)
    return rows


def trial_key(row):
    return row["method"], row["workers"], row["repeat"]


def output_signature(row):
    return row["records"], row["bases"], row["checksum"]


def run(args, manifest, entry, workers):
    config = {**manifest.get("s3_config", {}), **entry.get("s3_config", {})}
    methods = []
    baseline = entry.get("fastq_dump")
    if args.method in ("all", "dataplug"):
        methods.append("dataplug")
    if baseline is not None and args.method in ("all", "fastq-dump"):
        methods.append("fastq-dump")
    if not methods:
        raise ValueError("Selected object has no fastq-dump baseline")
    if "fastq-dump" in methods:
        if not args.fastq_dump.strip():
            raise ValueError("--fastq-dump is empty. Set the executable path or omit the option to use PATH.")
        if shutil.which(args.fastq_dump) is None:
            raise ValueError(f"fastq-dump executable was not found or is not executable: {args.fastq_dump}")

    git = subprocess.run(
        ["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True, check=False
    )
    common = {
        "id": entry["id"],
        "uri": entry["uri"],
        "format": entry["format"],
        "comparison_group": entry.get("comparison_group"),
        "workload": "full" if "limit" not in entry else "prefix",
        "git_commit": git.stdout.strip() or None,
        "hostname": socket.gethostname(),
        "slurm_job_id": os.getenv("SLURM_JOB_ID"),
        "slurm_array_task_id": os.getenv("SLURM_ARRAY_TASK_ID"),
        "cpu_allocation": args.cpu_allocation,
    }
    settings = {
        "entry": {key: value for key, value in entry.items() if key != "s3_config"},
        "s3_config": {key: value for key, value in config.items() if key not in {"credentials", "role_arn"}},
        "methods": methods,
        "workers": workers,
        "commit": common["git_commit"],
        "options": {
            name: getattr(args, name)
            for name in ("repeats", "chunks", "dump_chunks", "metadata", "fastq_dump", "checksum", "seed", "cpu_allocation")
        },
    }
    common["run_id"] = hashlib.sha256(json.dumps(settings, sort_keys=True).encode()).hexdigest()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    path = args.output_dir / f"{entry['id']}.jsonl"
    with path.open("a+b" if args.resume else "x+b") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError(f"Another benchmark task is writing to {path}") from error
        previous = read_checkpoint(stream, common["run_id"])
        return run_trials(stream, common, entry, config, methods, baseline, workers, args, previous)


def run_trials(stream, common, entry, config, methods, baseline, workers, args, previous):
    completed = {
        trial_key(row): row for row in previous if row["phase"] == "scan" and row["status"] == "ok"
    }
    reference = {row["method"]: output_signature(row) for row in completed.values()}
    randomizer = random.Random(args.seed)
    pending = []
    for repeat in range(1, args.repeats + 1):
        conditions = [(method, worker_count) for method in methods for worker_count in workers]
        randomizer.shuffle(conditions)
        pending.extend((method, count, repeat) for method, count in conditions if (method, count, repeat) not in completed)
    if args.resume:
        print(f"{entry['id']} resume: {len(completed)} completed, {len(pending)} pending", flush=True)

    obj = None
    failures = 0
    previous_prepare = next(
        (row for row in reversed(previous) if row["phase"] == "prepare" and row["status"] == "ok"), None
    )
    available = previous_prepare["available_units"] if previous_prepare else None
    needs_dataplug = any(method == "dataplug" for method, _, _ in pending)
    needs_spot_count = bool(pending and available is None and baseline is not None and "spots" not in baseline)
    if needs_dataplug or needs_spot_count:
        row = {"phase": "prepare", "status": "ok"}
        try:
            metadata = "require" if previous_prepare and args.metadata == "force" else args.metadata
            obj = prepare(entry, config, metadata, row)
            row["available_units"] = available_units(obj, entry["format"])
        except Exception as error:
            row.update(status="error", error=str(error))
            failures += 1
        write_result(stream, common, row)
        available = row.get("available_units", available)

    baseline_total = int(baseline["spots"]) if baseline is not None and "spots" in baseline else available
    totals = {"dataplug": available, "fastq-dump": baseline_total}
    if baseline is not None and available is not None and totals["fastq-dump"] != available:
        raise ValueError("Manifest SRA spot count disagrees with DataPlug metadata")

    for method, worker_count, repeat in pending:
        units = totals[method]
        limit = int(entry.get("limit", units or 0))
        row = {
            "phase": "scan",
            "method": method,
            "repeat": repeat,
            "workers": worker_count,
            "units": limit,
            "unit": "spot" if entry["format"] == "sra" else "record",
            "started_utc": datetime.now(timezone.utc).isoformat(),
            "status": "ok",
        }
        print(f"{entry['id']} {method} workers={worker_count} repeat={repeat} starting", flush=True)
        try:
            if (method == "dataplug" and obj is None) or units is None or not 1 <= limit <= units:
                raise ValueError("Workload length is unavailable or outside the object")
            run_trial(entry, config, obj, method, limit, worker_count, args, row)
            signature = output_signature(row)
            if reference.setdefault(method, signature) != signature:
                raise ValueError("FASTQ output changed across trials")
        except Exception as error:
            row.update(status="error", error=str(error))
            failures += 1
        write_result(stream, common, row)

    if len(reference) == 2 and reference["dataplug"] != reference["fastq-dump"]:
        write_result(stream, common, {
            "phase": "validation", "status": "error",
            "error": "DataPlug and fastq-dump FASTQ output signatures differ",
        })
        failures += 1
    return int(bool(failures))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--count", action="store_true", help="Print object count for Slurm submission")
    selection.add_argument("--index", type=int, help="Zero-based manifest index")
    selection.add_argument("--id", help="Manifest object ID")
    parser.add_argument("--output-dir", type=Path, default=Path("benchmark-results"))
    parser.add_argument("--workers", default=DEFAULT_WORKERS)
    parser.add_argument("--repeats", type=positive, default=3)
    parser.add_argument("--chunks", default="256", help="DataPlug chunks, or 'workers'")
    parser.add_argument(
        "--dump-chunks",
        help="fastq-dump ranges, or 'workers' (default: match --chunks)",
    )
    parser.add_argument("--method", choices=("all", "dataplug", "fastq-dump"), default="all")
    parser.add_argument("--metadata", choices=("reuse", "require", "force"), default="reuse")
    parser.add_argument("--fastq-dump", default="fastq-dump", help="Executable path")
    parser.add_argument("--checksum", action="store_true")
    parser.add_argument("--trace-sra", action="store_true", help="Log planned SRA ranges and per-slice spot progress")
    parser.add_argument("--resume", action="store_true", help="Resume from successful trials in the same output directory")
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--allow-oversubscribe", action="store_true")
    args = parser.parse_args()
    if args.dump_chunks is None:
        args.dump_chunks = args.chunks
    try:
        manifest = load_manifest(args.manifest)
        objects = manifest["objects"]
        if args.count:
            print(len(objects))
            return 0
        if args.index is not None and not 0 <= args.index < len(objects):
            raise ValueError("Object index is outside the manifest")
        entry = objects[args.index] if args.index is not None else next(
            (item for item in objects if item["id"] == args.id), None
        )
        if entry is None:
            raise ValueError(f"Unknown object ID: {args.id}")
        workers = sorted({positive(value) for value in args.workers.split(",")})
        for chunks in (args.chunks, args.dump_chunks):
            if chunks != "workers":
                positive(chunks)
        args.cpu_allocation = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
        if os.getenv("SLURM_CPUS_PER_TASK"):
            args.cpu_allocation = min(args.cpu_allocation, int(os.environ["SLURM_CPUS_PER_TASK"]))
        if workers[-1] > args.cpu_allocation and not args.allow_oversubscribe:
            raise ValueError(f"{workers[-1]} workers exceed the {args.cpu_allocation}-CPU allocation")
        return run(args, manifest, entry, workers)
    except (ValueError, KeyError, OSError) as error:
        parser.exit(2, f"{error}\n")


if __name__ == "__main__":
    sys.exit(main())

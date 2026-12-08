#!/usr/bin/env python3
"""Run one manifest object per allocation, with one JSONL result per trial."""

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from datetime import datetime, timezone
from functools import partial
import json
import multiprocessing
import os
from pathlib import Path
import random
import re
import socket
import subprocess
import sys
import time

from workloads import (
    FORMATS, Output, available_units, balanced_ranges, cloud_object, dataplug_slices,
    init_dataplug, read_dataplug, read_fastq_dump,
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
        execute = partial(read_dataplug, data_format=data_format, split=split, checksum=args.checksum)
        executor = partial(
            ProcessPoolExecutor,
            mp_context=multiprocessing.get_context("spawn"),
            initializer=init_dataplug,
            initargs=(entry, config),
        )
    else:
        baseline = entry["fastq_dump"]
        url = os.path.expandvars(baseline["url"])
        if not url.startswith(("http://", "https://")):
            raise ValueError("fastq_dump.url must resolve to an HTTP(S) URL")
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
    with executor(max_workers=metrics["active_workers"]) as pool:
        for result in pool.map(execute, tasks):
            output.add(result)
    metrics["scan_seconds"] = time.perf_counter() - start
    metrics["records"] = output.records
    metrics["bases"] = output.bases
    metrics["checksum"] = f"{output.checksum:032x}" if args.checksum else None
    expected = entry.get("expected_records")
    if expected is None and (data_format != "sra" or not split):
        expected = units
    if output.records == 0 or (expected is not None and output.records != int(expected)):
        raise ValueError(f"Got {output.records} records, expected {expected or 'a nonempty result'}")


def prepare(entry, config, args, metrics):
    start = time.perf_counter()
    obj = cloud_object(entry, config)
    metrics["size_bytes"] = obj.size
    ready = obj.is_preprocessed()
    if not ready and args.metadata == "require":
        raise RuntimeError("Preprocessing metadata is missing")
    metrics["reused_metadata"] = ready and args.metadata != "force"
    if not metrics["reused_metadata"]:
        options = dict(entry.get("preprocess_args", {}))
        if entry["format"] == "mgb":
            options.setdefault("map_workers", 1)
        obj.preprocess(force=args.metadata == "force", extra_args=options)
    metrics["prepare_seconds"] = time.perf_counter() - start
    import dataplug

    metrics["dataplug_path"] = str(Path(dataplug.__file__).resolve())
    return obj


def write_result(stream, common, row):
    stream.write(json.dumps({**common, **row}) + "\n")
    stream.flush()
    label = row.get("method", row["phase"])
    print(f"{common['id']} {label} workers={row.get('workers', '-')} {row['status']}", flush=True)


def run(args, manifest, entry, workers):
    config = {**manifest.get("s3_config", {}), **entry.get("s3_config", {})}
    methods = []
    baseline = entry.get("fastq_dump")
    if args.method in ("all", "dataplug"):
        methods.append("dataplug")
    if baseline and args.method in ("all", "fastq-dump"):
        methods.append("fastq-dump")
    if not methods:
        raise ValueError("Selected object has no fastq-dump baseline")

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
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with (args.output_dir / f"{entry['id']}.jsonl").open("x", encoding="utf-8") as stream:
        return run_trials(stream, common, entry, config, methods, baseline, workers, args)


def run_trials(stream, common, entry, config, methods, baseline, workers, args):
    obj = None
    failures = 0
    if "dataplug" in methods or "spots" not in baseline:
        row = {"phase": "prepare", "status": "ok"}
        try:
            obj = prepare(entry, config, args, row)
            row["available_units"] = available_units(obj, entry["format"])
        except Exception as error:
            row.update(status="error", error=str(error))
            failures += 1
        write_result(stream, common, row)
        available = row.get("available_units")
    else:
        available = None

    totals = {"dataplug": available, "fastq-dump": int(baseline["spots"]) if baseline and "spots" in baseline else available}
    if baseline and available is not None and totals["fastq-dump"] != available:
        raise ValueError("Manifest SRA spot count disagrees with DataPlug metadata")

    reference = {}
    randomizer = random.Random(args.seed)
    for repeat in range(1, args.repeats + 1):
        conditions = [(method, worker_count) for method in methods for worker_count in workers]
        randomizer.shuffle(conditions)
        for method, worker_count in conditions:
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
            try:
                if units is None or not 1 <= limit <= units:
                    raise ValueError("Workload length is unavailable or outside the object")
                run_trial(entry, config, obj, method, limit, worker_count, args, row)
                signature = row["records"], row["bases"], row["checksum"]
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
    parser.add_argument("--dump-chunks", default="workers", help="fastq-dump ranges, or 'workers'")
    parser.add_argument("--method", choices=("all", "dataplug", "fastq-dump"), default="all")
    parser.add_argument("--metadata", choices=("reuse", "require", "force"), default="reuse")
    parser.add_argument("--fastq-dump", default="fastq-dump", help="Executable path")
    parser.add_argument("--checksum", action="store_true")
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--allow-oversubscribe", action="store_true")
    args = parser.parse_args()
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

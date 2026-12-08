#!/usr/bin/env python3
"""Summarize benchmark JSONL results as CSV on stdout."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
from statistics import median
import sys


def read_results(path):
    """Use the latest attempt for each checkpointed trial."""
    latest = {}
    legacy = []
    with path.open("rb") as file:
        for line in file:
            if not line.endswith(b"\n"):
                break
            row = json.loads(line)
            if "run_id" not in row:
                legacy.append(row)
                continue
            key = row["run_id"], row["phase"], row.get("method"), row.get("workers"), row.get("repeat")
            latest[key] = row
    return legacy + list(latest.values())


def summarize(rows):
    scans = defaultdict(list)
    for row in rows:
        if row["phase"] == "scan":
            key = row["git_commit"], row.get("run_id"), row["id"], row["method"], row["workers"]
            scans[key].append(row)

    summaries = []
    for (commit, run_id, name, method, workers), trials in sorted(scans.items(), key=lambda item: str(item[0])):
        valid = [trial for trial in trials if trial["status"] == "ok"]
        exemplar = trials[0]
        signatures = {(trial["records"], trial["bases"], trial["checksum"]) for trial in valid}
        configurations = {(trial["units"], trial["chunks"], trial["cpu_allocation"]) for trial in valid}
        output_matches = len(signatures) == 1 and len(configurations) == 1
        records, bases, checksum = next(iter(signatures)) if output_matches else (None, None, None)
        elapsed = [trial["scan_seconds"] for trial in valid] if output_matches else []
        scan_time = median(elapsed) if elapsed else None
        summaries.append({
            "git_commit": commit,
            "run_id": run_id,
            "id": name,
            "format": exemplar["format"],
            "comparison_group": exemplar["comparison_group"] or name,
            "workload": exemplar["workload"],
            "method": method,
            "workers": workers,
            "active_workers": exemplar.get("active_workers"),
            "chunks": exemplar.get("chunks"),
            "cpu_allocation": exemplar["cpu_allocation"],
            "valid_trials": len(valid),
            "failed_trials": len(trials) - len(valid),
            "records": records,
            "bases": bases,
            "checksum": checksum,
            "scan_median_seconds": scan_time,
            "scan_min_seconds": min(elapsed) if elapsed else None,
            "scan_max_seconds": max(elapsed) if elapsed else None,
            "partition_median_seconds": median(trial["partition_seconds"] for trial in valid) if elapsed else None,
            "records_per_second": records / scan_time if scan_time else None,
            "elapsed_seconds": " ".join(f"{value:.6f}" for value in elapsed),
        })

    one_worker = {}
    baselines = defaultdict(list)
    for row in summaries:
        if not row["scan_median_seconds"] or row["failed_trials"]:
            continue
        if row["workers"] == 1:
            one_worker[row["git_commit"], row["run_id"], row["id"], row["method"]] = row["scan_median_seconds"]
        if row["method"] == "fastq-dump":
            baselines[row["git_commit"], row["comparison_group"], row["workload"], row["workers"]].append(row)

    for row in summaries:
        scan_time = row["scan_median_seconds"] if not row["failed_trials"] else None
        single = one_worker.get((row["git_commit"], row["run_id"], row["id"], row["method"]))
        row["speedup_vs_one_worker"] = single / scan_time if single and scan_time else None
        row["fastq_dump_over_dataplug"] = None
        row["baseline_signature"] = None
        if row["method"] != "dataplug" or not scan_time:
            continue
        candidates = baselines[row["git_commit"], row["comparison_group"], row["workload"], row["workers"]]
        if len(candidates) != 1:
            continue
        baseline = candidates[0]
        if any(baseline[key] != row[key] for key in ("records", "bases", "checksum")):
            row["baseline_signature"] = "different"
        else:
            row["baseline_signature"] = "checksum" if row["checksum"] else "counts"
            row["fastq_dump_over_dataplug"] = baseline["scan_median_seconds"] / scan_time
    return summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs="+", help="JSONL files or result directories")
    args = parser.parse_args()
    paths = sorted({file for path in args.paths for file in (path.glob("*.jsonl") if path.is_dir() else [path])})
    rows = []
    for path in paths:
        rows.extend(read_results(path))
    report = summarize(rows)
    if not report:
        parser.exit(1, "No scan trials found\n")
    writer = csv.DictWriter(sys.stdout, fieldnames=list(report[0]))
    writer.writeheader()
    writer.writerows(report)
    failures = sum(row["status"] != "ok" for row in rows)
    mismatches = sum(row["baseline_signature"] == "different" for row in report)
    if failures or mismatches:
        print(f"{failures} failed result rows, {mismatches} mismatching baseline comparisons", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

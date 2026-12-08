# Resuming a Slurm run

Submit the original job with `--resume` or add it when submitting again after a
timeout. Use the same checkout, manifest, benchmark arguments, CPU allocation,
and output directory on shared storage. You can increase the Slurm time limit.
For example, to resubmit array task 0:

```bash
sbatch --array=0 --cpus-per-task=4 --mem=16G --time=02:00:00 \
  benchmarks/slurm.sbatch pilot.json \
  --workers 1,2,4 --repeats 1 --chunks 8 --checksum \
  --output-dir pilot-results --resume
```

Use the worker counts and options from your original submission. You can also
resubmit the entire array. Completed objects exit without preparing or scanning
again. The runner records each completed trial in JSONL, skips successful trials
on restart, and retries failed trials and any trial interrupted before its
result was written. It resumes between trials. If one trial exceeds the job time
limit on its own, request a longer allocation.

The summary uses the latest attempt for each trial, and the raw JSONL retains
the errors from previous attempts. Result files created before checkpointing
lack the configuration fingerprint. Start those runs in a new output directory
with the updated runner.

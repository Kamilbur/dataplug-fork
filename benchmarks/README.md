# Benchmarking SRA with matched chunks

For a matched SRA comparison, use the same spot range and chunk count for both
methods. By default, `fastq-dump` inherits `--chunks` from DataPlug. With
`--chunks 8 --workers 1,2,4`, both methods divide the requested spots into eight
identical ranges (or fewer when there are fewer spots). The worker count controls
how many ranges run concurrently. Use `--dump-chunks workers` to run a separate
experiment with one `fastq-dump` range per worker.

Use a new output directory when changing the chunk policy. To resume an older
run that used one `fastq-dump` range per worker, pass `--dump-chunks workers`
explicitly and keep its other settings.

## Resuming a Slurm run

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

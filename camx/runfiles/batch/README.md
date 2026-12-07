# CAMx on Google Cloud Batch

Each CAMx period is submitted as a **single Batch job with one task** that
iterates the pre-staged `CAMx.in` files in date order.

A run may be segmented into periods (e.g. `Q1`, `Q2`, ...) or have a single
unsegmented period, conventionally named `full`. Either way, config lives in
`templates/run.env.<run>.<period>`.

## Files

| File | Purpose |
|------|---------|
| `templates/run.env.<run>.<period>` | Per-run/period compute + window (machine type, MPI/OMP, dates, grid) |
| `templates/CAMx.in.template.<run>` | Full namelist with `$VAR` placeholders (shared across a run's periods) |
| `templates/run_env_lib.sh` | Shared helper: discovers periods for a run |
| `00-setup-run.sh <run> [period]` | Render one `CAMx.in` per day, stage to the bucket |
| `01a-create-camx-template.sh <run> [period]` | One-time shielded GCE instance template (per machine type; idempotent) |
| `01b-submit-camx-batch.sh <run> [period]` | Submit one Batch job per period |
| `camx_batch_task.sh` | Runs inside the container; loops days sequentially |

`00-setup-run.sh` and `01b-submit-camx-batch.sh` accept an optional `[period]`
argument. If omitted, they discover and loop over every
`templates/run.env.<run>.*` file found (e.g. `Q1`, `Q2`, or just `full`) so you
don't have to invoke them once per period.

`01a-create-camx-template.sh` only needs `MACHINE_TYPE`, which is normally the
same across a run's periods, so it reads just one `run.env` file (an explicit
`[period]`, or the first one found) rather than looping.

## Bucket layout

```
gs://<bucket>/CAMx/
  <run>/<PERIOD>/<YYYYMMDD>/CAMx.in
  outputs/<run>/<PERIOD>/...
  scripts/camx_batch_task.sh
```
The `CAMx/` prefix is mounted at `/mnt/gcs` inside the container, so all paths
embedded in `CAMx.in` use `/mnt/gcs/...`.

## Usage

```bash
# Process every period found for run1 (e.g. Q1 and Q2)
./00-setup-run.sh run1
./01a-create-camx-template.sh run1
./01b-submit-camx-batch.sh run1

# Or target a single period
./00-setup-run.sh run1 Q1
./01a-create-camx-template.sh run1 Q1
./01b-submit-camx-batch.sh run1 Q1
```

## Adding more runs

Copy `templates/run.env.run1.<period>` → `run.env.run2.<period>` (or
`run.env.run2.full` if unsegmented) and `templates/CAMx.in.template.run1` →
`CAMx.in.template.run2`, then edit the compute settings and namelist as
needed. Add more periods to an existing run by cloning
`run.env.<run>.Q1` → `run.env.<run>.Q2`, etc.


# Running on a job scheduler

[日本語](README.ja.md)

AMIPA has no scheduler-specific syntax (it differs per site). Write the job script in your site's format and call `amipa prep run` inside it. The resources needed are shown by:

```bash
amipa prep plan --gfa graph.gfa --out graph.amipa --threads 24
amipa prep plan ... --json          # for generating job scripts
```

Copy one of these templates:

| File | For |
|---|---|
| `age-per-stage.sh` | A job that runs one step (AGE/SGE). Calls `amipa prep run --only <step>` |
| `age-submit.sh` | Submits one job per step, chained by dependencies (AGE/SGE). The order of steps and their resources come from `amipa prep plan --json` |
| `slurm-per-stage.sbatch` | A job that runs one step (Slurm) |

To run all steps in one job you need no template: call `amipa prep run --gfa ... --out ... --threads $NSLOTS --tmp <node-local dir>` without `--only` in your job script.

When running step by step, follow the order of steps printed by `amipa prep plan` (or its `--json`). Always run `tiled` (the tile index for drawing): without it the viewer cannot open the DB.

## Which to choose

One job is simple and needs no `--only` (fine up to medium-sized graphs). However, only the layout step uses many cores, so the other steps hold the slots without using them. At whole-genome scale (about 11 hours) this wastes some 200 core-hours.

With one job per step, each step requests only what it needs. Chain the jobs with the scheduler's dependencies (`-hold_jid` on AGE, `--dependency=afterok:` on Slurm). Note that a later step may still start when an earlier one failed (a dependency often means "finished", not "succeeded"). AMIPA stops at once if its inputs are missing, so no broken output is produced.

## Temporary space (important)

The caller chooses it and passes it in. The image does not hard-code any location.

```bash
SCRATCH="${TMPDIR:-/tmp/$USER}/amipa"      # fast node-local disk
mkdir -p "$SCRATCH"
apptainer exec --cleanenv -B "$SCRATCH:/scratch" amipa-prep.sif \
    amipa prep run --only emit ... --tmp /scratch
```

`--tmp`, where the multi-layer SQLite is built, is written randomly and needs a local disk. The ribbon `--spill` is written sequentially, so shared storage is fine, but it can need much more space. In that case pass them separately (`-B "$SPILL:/spill" ... --spill /spill`).

## Changing the request after submission

If the estimate is too large, the job may wait a long time for resources. While a job is still waiting you can lower its request (it cannot be changed once running):

```bash
# AGE / SGE: where both s_vmem and mem_req are set, change them together (a mismatch is rejected)
qalter -l s_vmem=12G,mem_req=12G <job ID>
qstat -j <job ID> | grep hard_resource     # check that it took effect

# Slurm
scontrol update JobId=<job ID> MinMemoryNode=96G
```

After one run, check the measured usage with `qacct -j <job ID>` (AGE) or `sacct -j <job ID> --format=MaxVMSize` (Slurm) and use it next time. `amipa prep plan` gives only a starting point.

## The reads step depends on the amount of GAF

The other steps scale with the size of the GFA, but `reads` keeps an index of reads per node in memory, so it depends on the amount of GAF. Pass `--reads` to `amipa prep plan` as well to include it in the estimate.

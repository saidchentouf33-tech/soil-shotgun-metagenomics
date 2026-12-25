# Notes for Claude (project context and handoff)

## What this project is
Shotgun metagenomics of 49 wheat-field soil samples (pilot: `ZTY3VG_1_rerun_sample_5_5`, ~7 M read pairs).
Goal: a publication describing everything in the soil (bacteria, archaea, fungi, protists, viruses,
wheat and human DNA), function, and bacterial nitrogen/phosphorus cycling genes, compared between treatments.

## Two ways to run
- **HPC (SLURM), now the main plan:** `run_pipeline.sh` + `workflow/*.sbatch`, settings in `config/project.env`,
  pre-filled for the **Toubkal** supercomputer (UM6P), guide in `docs/TOUBKAL.md`. HPC team answer (2026-11-17):
  - `himem` partition, 1.5 TB nodes; `compute` partition, ~178 GB nodes; 56 cores each.
  - Apptainer is available; no package installs, so Java and Python come from conda (`envs/hpc-tools.yml`).
  - Unrestricted internet; no shared databases; large data on Lustre `~/lustre/...`.
  - From the user guide: 36 h max walltime; account `<PROJECT>-DEFAULT-CPU` (`mybalance`); himem limit 112 cores per user.
  - How the code handles it:
    - `SLURM_MAX_WALLTIME` caps job times.
    - Head jobs 1, 4, 5 and the DB download self-requeue via `workflow/requeue.sh` (USR1 15 min before the limit, `scontrol requeue`, same job ID).
    - Nextflow picks `himem` for tasks over 170 GB (`conf/slurm.config`).
    - `bash run_pipeline.sh databases` submits all DBs plus the host index.
    - Optional `SLURM_QOS_HEAD=long-cpu` if granted.
  - Still to fill in by the user on Toubkal: `PROJECT_SPACE` and `SLURM_ACCOUNT` (both `CHANGE_ME`).
- **One Linux PC, sample by sample (current plan):** `run_local.sh`, settings in `config/local.env`,
  guide in `docs/LOCAL.md`. Sets `LOCAL_MODE=1` and reuses the sbatch scripts.

## Local mode, key facts
- Commands: `check`, `setup`, `databases`, `sheets`, `sample <ID>`, `samples [N]`, `status`,
  `final [--partial]`, plus `--dry-run`. Done flags live in `$OUT_DIR/local_status`; re-running resumes.
- `bin/local_resources.sh` picks a RAM tier: full ≥288 GB (core_nt + nr_euk), large ≥248 (PlusPFP + nr_euk),
  medium ≥120 (PlusPFP-16 + proGenomes + fungi), small ≥60 (PlusPFP-16 + RefSeq-ref + fungi, no GTDB-Tk),
  below 60 GB refused. The tier is locked in `params_used/local_tier.txt` for all samples.
- Per-sample steps: `0 1 3 6 8 4` (FASTQ check, taxprofiler, wheat/human mapping, HUMAnN, N/P genes in reads, MAG).
  `final` reruns taxprofiler and mag on the full sheet with `-resume`, then sylph, HUMAnN join,
  N/P on MAGs (step 9), funcscan and the R summary.
- Each Nextflow pipeline has its own launch dir (`nf_launch_dir`), so `-resume` picks the right cache.
- Container engine: apptainer, singularity or docker (`workflow/container.sh`).
- Local binning mode is `own` (HPC uses `group`); InterProScan off by default. Both must be stated in Methods.

## Status (2026-12-25) — running on Toubkal
Settings in `config/project.env` are filled in: `PROJECT_SPACE=$HOME/lustre/soil_micro-ktpne2m6h0a/users/said.chentouf`
(resolved with `readlink -f` to `/srv/lustre01/project/...`), `SLURM_ACCOUNT=SOIL_MICRO-KTPNE2M6H0A-DEFAULT-CPU`.
Work is on branch `claude/db-download-integrity` (not merged to main yet).

### Data
- Provider delivered **9P2LSZ_fastq.zip** (81.5 GB, 192 files) = 48 samples x {R1, R2, hostremoved_R1, hostremoved_R2}.
  Copied from the user's personal OneDrive with rclone (config in `~/.config/rclone`), checksum verified.
- Unzipped to `$PROJECT_SPACE/soil_wheat_shotgun/raw_fastq` **without** `hostremoved` copies (the pipeline
  removes human reads itself) and **without** sample 5: **94 files = 47 samples**.
- Sample 5 was re-sequenced (**ZTY3VG**, `rerun_sample_5_5`) because the first run had too few reads;
  the user chose to drop the old run and use the rerun only. The rerun is still in OneDrive, not yet copied.
- So: 48 biological samples (sample_1 .. sample_48), not 49. Pilot = the ZTY3VG rerun of sample 5.
- `config/metadata.csv` (sample -> treatment) is still missing; the user has to supply the treatments.

### Lessons about Toubkal (all fixed in this branch)
- **Login node:** 1 CPU, 20 GB memory limit per user, fast internet. Compute nodes: fast CPUs but
  internet at ~80 KB/s. So downloads run on the login node, container builds and heavy steps as jobs.
- **Single-stream HTTP is slow** (~100 KB/s to the Kaiju bucket): `get_url` uses `aria2c -x16` (20 MiB/s);
  install with `conda install -n soil-meta-tools -c conda-forge aria2` and activate the env first.
- **Lustre evictions** ("Cannot send after transport endpoint shutdown") silently corrupted finished
  downloads: `fetch` now tests every archive and re-downloads a bad one.
- **`~/lustre` is a symlink**: paths through it are broken inside Apptainer, hence `readlink -f`.
- **Apptainer image pulls into Lustre failed** ("input/output error"): run with
  `APPTAINER_CACHEDIR=/tmp/$USER/apptainer_cache`.
- **`sylph-tax download`** hangs or returns HTTP 504: 3 tries of 30 min, then the other modules continue.
- NCBI is slow from Toubkal; the human T2T genome now comes from the T2T consortium S3 bucket.
- R 4.4 has no ANCOMBC/MaAsLin2 build: `envs/r-analysis.yml` uses R 4.5.

### Databases (in `$PROJECT_SPACE/databases`)
Done: `taxdump`, `hosts`, `npcycle` (incl. 28,038 KOfam profiles). sylph: the 5 `.syldb` files are there
but the taxonomy failed, so no `.done` flag — re-run `bash db/download_databases.sh sylph`.
Downloading on the login node with aria2c: kaiju, kraken2, humann. Still to do: metaphlan, mag (as a
compute-node job, because they pull containers), then `bash run_pipeline.sh databases hostindex`.

### Next
1. Finish the databases; check with `ls -a $DB_DIR | grep done` (9 modules) and the `hostindex` job.
2. Copy the ZTY3VG rerun of sample 5 into `raw_fastq`.
3. Write `config/metadata.csv` from the user's treatment table.
4. `bash run_pipeline.sh --dry-run`, then the pilot sample, then all 48.
   Nothing of the pipeline itself has been run on real data yet.

## Status (2026-11-19)
- Toubkal setup tested only with dry runs and a simulated requeue signal; nothing run on Toubkal yet.
- Local mode was tested on Windows with stubs and dry runs only. No real Nextflow, container
  or database run has happened yet.
- Next: on the Linux PC run `bash run_local.sh check`, report RAM/cores/disk, then `setup`,
  `databases` (in tmux), `sheets`, the pilot sample, then `samples`, then `final`.
  Debug failures from `logs/local/<sample>.<step>.log`.
- Raw FASTQ files are not in git. Copy them to `RAW_DIR` on the Linux PC.
- Commits end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

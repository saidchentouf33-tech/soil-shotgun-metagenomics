# Notes for Claude (project context and handoff)

## What this project is
Shotgun metagenomics of 49 wheat-field soil samples (pilot: `ZTY3VG_1_rerun_sample_5_5`, ~7 M read pairs).
Goal: a publication describing everything in the soil (bacteria, archaea, fungi, protists, viruses,
wheat and human DNA), function, and bacterial nitrogen/phosphorus cycling genes, compared between treatments.

## Two ways to run
- **HPC (SLURM):** `run_pipeline.sh` + `workflow/*.sbatch`, settings in `config/project.env`.
  The HPC team has not answered the access request yet, so this is on hold.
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

## Status (2026-11-19)
- Local mode was tested on Windows with stubs and dry runs only. No real Nextflow, container
  or database run has happened yet.
- Next: on the Linux PC run `bash run_local.sh check`, report RAM/cores/disk, then `setup`,
  `databases` (in tmux), `sheets`, the pilot sample, then `samples`, then `final`.
  Debug failures from `logs/local/<sample>.<step>.log`.
- Raw FASTQ files are not in git. Copy them to `RAW_DIR` on the Linux PC.
- Linux PC project folder: `/home/c3s/Documents/SAID_WORK` (renamed from `SAID WORK`);
  raw FASTQ in `SAID_WORK/shotgun_sequencing` (= default RAW_DIR). `config/local.env` puts RAW/OUT/WORK/DB under `PROJECT_ROOT` (default: the folder
  holding the clone); `run_local.sh` refuses any path with a space.
- Commits end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

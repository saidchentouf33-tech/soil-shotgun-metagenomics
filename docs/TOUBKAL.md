# Running on the Toubkal supercomputer (UM6P)

`config/project.env` is already set up for Toubkal. These values come from the HPC team's
answer (November 2026) and the Toubkal user guide:

| Toubkal | Value used here |
|---|---|
| Normal partition | `compute`: 56 cores, ~178 GB RAM per node |
| Big-memory partition | `himem`: 56 cores, ~1.4 TB RAM per node (Kraken2 core_nt, Kaiju nr_euk, MEGAHIT) |
| Account | `<PROJECT>-DEFAULT-CPU`; list yours with `mybalance` |
| Maximum walltime | 36 h (QoS `default-cpu` and `himem-cpu`) |
| himem limit | 112 cores per user at the same time, so 3 big tasks run in parallel |
| Containers | Apptainer/Singularity, always available, no module needed |
| Software | No system installs. Java 17 and Python come from your own conda environment |
| Internet | Unrestricted, so downloads run as normal batch jobs |
| Large data | Lustre, under `~/lustre/...` |

The full workflow is the same as described in the README. Toubkal changes three things:

1. **36 h limit.** Jobs that would run longer are submitted with 36 h. The Nextflow
   "head" jobs (steps 1, 4, 5) and the database download re-queue themselves about 15 min
   before the limit, keeping the same job ID so the next steps keep waiting. When a job
   restarts, Nextflow continues with `-resume` and downloads continue where they stopped.
   Finished tasks are kept; tasks that were still running at that moment start again.
   No single task needs more than 36 h for samples of this size.
2. **Partition by memory.** Each Nextflow task is sent automatically to `compute`, or to
   `himem` if it asks for more than 170 GB of RAM.
3. **Paths on Lustre.** Raw data, results, work files, databases, container images and
   Nextflow's own files all go under `PROJECT_SPACE`, so your home folder stays small.

## 1. First login

SSH works only from inside the UM6P network (or VPN):

```bash
ssh <username>@toubkal.hpc.um6p.ma
mybalance            # your Slurm accounts: note the one ending in -DEFAULT-CPU
ls ~/lustre          # your Lustre project(s); look inside for users/<username>
```

## 2. Get the code

The GitHub repository is private. Use a GitHub personal access token as the password, or
add an SSH key from Toubkal to your GitHub account.

```bash
cd ~
git clone https://github.com/saidchentouf33-tech/soil-shotgun-metagenomics.git
cd soil-shotgun-metagenomics
```

## 3. Edit two lines in `config/project.env`

```bash
nano config/project.env
```

- `PROJECT_SPACE="$HOME/lustre/<project>/users/<username>"`: your Lustre folder from step 1.
- `SLURM_ACCOUNT="<PROJECT>-DEFAULT-CPU"`: your account from `mybalance`.

Then add the sample table:

```bash
cp config/metadata.example.csv config/metadata.csv && nano config/metadata.csv
```

`run_pipeline.sh` refuses to start while either value still says `CHANGE_ME`.

## 4. Java 17, Python and R (conda in your home, once)

```bash
cd ~
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p ~/miniforge3
~/miniforge3/bin/conda init bash && source ~/.bashrc
cd ~/soil-shotgun-metagenomics
conda env create -f envs/hpc-tools.yml      # Java 17 + Python 3.12  -> soil-meta-tools
conda env create -f envs/r-analysis.yml     # R packages for the statistics -> soil-meta-r
bash bin/install_nextflow.sh                # Nextflow 26.04.0 into bin/
```

The scripts activate `soil-meta-tools` themselves (`NF_CONDA_ENV`, `CONDA_BASE` in
project.env), including inside batch jobs. If your home quota is small, install Miniforge
under `PROJECT_SPACE` instead and set `CONDA_BASE` to that path.

## 5. Copy the raw FASTQ files

From the computer that holds the data, on the UM6P network:

```bash
rsync -avP /path/to/raw_fastq/ <username>@toubkal.hpc.um6p.ma:~/lustre/<project>/users/<username>/soil_wheat_shotgun/raw_fastq/
```

## 6. Databases (one job chain, ~1–2 days)

```bash
bash run_pipeline.sh databases          # all databases, then the human+wheat index
squeue -u $USER                         # watch; log in logs/db_download_<jobid>.log
```

The Kraken2 and Kaiju folders are striped over 4 Lustre targets (`lfs setstripe -c 4`),
so the 200+ GB indexes load faster.

## 7. Pilot first, then everything

Put only the pilot sample's FASTQ files in `RAW_DIR` first:

```bash
bash run_pipeline.sh --dry-run          # shows the sbatch commands, submits nothing
bash run_pipeline.sh                    # submits all steps with dependencies
squeue -u $USER
```

When the pilot looks right, copy the other 48 samples into `RAW_DIR` and run
`bash run_pipeline.sh` again. Nextflow reuses the pilot's finished tasks (`-resume`).

## Optional: ask for a longer QoS

The Toubkal policy lists `long-cpu` (1 week) as a special QoS granted on request
(support-hpc@um6p.ma). With it, the head jobs never have to re-queue. If it is granted,
set this in `config/project.env`:

```bash
export SLURM_QOS_HEAD="long-cpu"
```

## If something fails

- **Head job logs:** `logs/01_taxprofiler_<id>.log`, `logs/04_mag_<id>.log`,
  `logs/05_funcscan_<id>.log`. A re-queued job appends to the same log.
- **Nextflow reports:** `results/*/pipeline_info/`. The failing task's folder is printed
  in the log; `.command.err` inside it has the error.
- **Re-running:** run the same step again, e.g. `bash run_pipeline.sh 4`. Finished work is reused.

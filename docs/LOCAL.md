# Running on one Linux computer (no HPC)

`run_local.sh` runs the same steps as the HPC launcher. It processes **one sample at a
time** and runs the shared steps once at the end. It measures the computer's CPUs and RAM
and picks the largest databases that fit in memory. Every finished step is recorded, so
after an interruption (Ctrl-C, reboot, power cut) you run the same command again and it
continues where it stopped.

## 1. What the computer needs

| | Minimum | Comfortable | Same databases as the HPC |
|---|---|---|---|
| RAM | 64 GB | 128 GB | 288 GB or more |
| CPU cores | 8 | 16–32 | 32+ |
| Free disk (SSD best) | ~0.5 TB | ~1 TB | ~1.5 TB |
| OS | 64-bit Linux (Ubuntu 22.04/24.04, Debian, Rocky…) | | |

RAM decides which databases fit (they are loaded completely into memory):

| Tier (automatic) | RAM | Kraken2 / Bracken | Kaiju (protein) | GTDB-Tk |
|---|---|---|---|---|
| `full` | ≥ 288 GB | core_nt (all NCBI nt) | nr_euk | yes |
| `large` | ≥ 248 GB | PlusPFP (RefSeq incl. plants, fungi, protozoa, human) | nr_euk | yes |
| `medium` | ≥ 120 GB | PlusPFP-16 (16 GB version) | proGenomes3 + fungi | yes |
| `small` | ≥ 60 GB | PlusPFP-16 | RefSeq-ref + fungi | no |

These tools run at full power on **every** tier, because they need little RAM:
- sylph, which profiles against GTDB r232, the 40,000 soil MAGs, fungi, eukaryotes and viruses;
- MetaPhlAn 4;
- HUMAnN;
- the human and wheat mapping;
- assembly and binning;
- the nitrogen and phosphorus gene analyses (NCycDB, PCycDB, KOfam).

The smaller tiers mainly reduce the Kraken2/Kaiju share of classified reads. The tier is
stated in `results/params_used/local_tier.txt` for the Methods section. **Keep one tier for
all 49 samples.** The runner refuses to continue if the settings change midway.

## 2. Install the software (once)

On Ubuntu/Debian:

```bash
sudo apt update
sudo apt install -y openjdk-17-jre-headless python3 wget curl unzip git
```

Container engine, choose one:

```bash
# Docker (simplest on a personal computer)
sudo apt install -y docker.io
sudo usermod -aG docker $USER      # then log out and back in
```

```bash
# or Apptainer (same as on most HPCs)
sudo add-apt-repository -y ppa:apptainer/ppa && sudo apt install -y apptainer
```

R for the final statistics (optional until the end):

```bash
# Miniforge, then the project environment
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b && ~/miniforge3/bin/conda init bash && exec bash
conda env create -f envs/r-analysis.yml
```

## 3. Get the code and set the paths

Everything lives in one project folder (`PROJECT_ROOT`), by default the folder you clone
the repository into. **Paths must not contain spaces** (Nextflow and several tools break);
`run_local.sh` stops with an error if they do.

```bash
mkdir -p ~/Documents/SAID_WORK && cd ~/Documents/SAID_WORK
git clone https://github.com/saidchentouf33-tech/soil-shotgun-metagenomics.git
cd soil-shotgun-metagenomics
cp config/metadata.example.csv config/metadata.csv && nano config/metadata.csv
```

Resulting layout (change single paths in `config/local.env` if, e.g., databases go on another disk):

```
~/Documents/SAID_WORK/
├── soil-shotgun-metagenomics/   this repository
├── shotgun_sequencing/          RAW_DIR  – all raw *_R1/_R2 fastq.gz, directly in this folder
├── soil_data/results/           OUT_DIR
├── soil_data/work/              WORK_DIR – temporary, delete after 'final'
└── databases/                   DB_DIR   – 220–760 GB depending on the tier
```

Copy all raw FASTQ files (both runs of a sample, if you have them) into `RAW_DIR`.

## 4. Check, install Nextflow, download databases

```bash
bash run_local.sh check          # RAM tier, disk, missing software
bash run_local.sh setup          # Nextflow 26.04.0 into bin/
bash run_local.sh databases      # 1–2 days; resumable: run it again if interrupted
```

The download runs in the foreground. Use `screen` or `tmux` so it keeps going if you close
the terminal:

```bash
tmux new -s db
bash run_local.sh databases
# detach: Ctrl-b then d   |   come back: tmux attach -t db
```

## 5. Run sample by sample

```bash
bash run_local.sh sheets                         # finds samples, shows how many
bash run_local.sh sample ZTY3VG_1_rerun_sample_5_5   # the pilot sample first
bash run_local.sh status                         # what is done
bash run_local.sh samples                        # all remaining samples, one after another
bash run_local.sh samples 5                      # or just the next 5
```

For each sample the runner performs these steps in order:
- **0** checks the FASTQ files;
- **1** runs taxprofiler (QC, human removal, Kraken2/Bracken, Kaiju, MetaPhlAn, Nonpareil);
- **3** maps reads to the human and wheat genomes;
- **6** runs HUMAnN;
- **8** counts nitrogen and phosphorus genes in the reads;
- **4** assembles and bins genomes.

Logs are in `logs/local/<sample>.<step>.log`. If a step fails, the runner prints the end of
that log and stops. Fix the problem (or send the log), then run the same command again.

The reads from a pilot sample of about 7 M pairs take roughly 6–12 h on 16 cores and 128 GB
of RAM. Assembly and HUMAnN take the longest.

## 6. After all samples: shared steps and statistics

```bash
bash run_local.sh final
```

This command:
- builds the merged taxonomy tables (Nextflow takes the per-sample results from its cache);
- runs GTDB-Tk on all genomes, if the tier includes it;
- runs sylph on all samples and joins the HUMAnN tables;
- builds the bacterial MAG catalogue for the N/P pathways, with CoverM abundance per sample;
- runs functional screening (funcscan);
- writes the summary tables, R statistics and figures to `results/07_summary`.

`bash run_local.sh final --partial` gives a preliminary summary before every sample is done.
Keep `WORK_DIR` until `final` has finished; delete it afterwards to recover space.

## Differences from the HPC run (state them in the Methods)

- **Binning:** each sample's reads are mapped to its own assembly (`binning_map_mode own`).
  On the HPC, reads of all samples in a treatment were mapped together (`group`), which
  usually gives somewhat more and better MAGs. `group` mode needs every sample at once, so
  it does not fit a sample-by-sample run. Bacterial genomes are still pooled across samples
  in step 9 (dRep catalogue + CoverM), so treatments are compared on one genome set.
- **Databases:** follow the tier, as shown in `params_used/local_tier.txt`.
- **InterProScan** is off by default (its database is ~100 GB). dbCAN CAZymes, ARGs and
  antiSMASH still run. Turn it on with `RUN_INTERPROSCAN=true bash run_local.sh final`.

## Useful overrides (one-off, on the command line)

```bash
LOCAL_CPUS=12 LOCAL_MEMORY_GB=100 bash run_local.sh samples   # leave resources for other work
KAIJU_DB=progenomes bash run_local.sh check                   # see the effect of a choice
LOCAL_SAMPLE_STEPS="0 1" bash run_local.sh samples            # quick profiling of all samples first
```

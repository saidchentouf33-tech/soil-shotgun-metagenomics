# Soil shotgun metagenomics workflow (HPC or a single Linux computer)

Reproducible workflow for paired-end Illumina shotgun metagenomes from soil, built to
**identify as much of each sample as possible across all domains of life**: bacteria,
archaea, fungi and other microbial eukaryotes, plants (wheat), animals (human), and viruses.
It also recovers genomes that no reference database contains, profiles function, and
produces the statistics and figures for a publication.

It was designed on a pilot sample (`ZTY3VG_1_rerun_sample_5_5`, 6.86 M read pairs) and runs
the full set of 49 samples with one command.

> **Why more than one database?** The pilot sample matched GTDB genomes for only 7.7 % of
> reads. That is normal for soil, where most organisms have no sequenced relative. The
> workflow raises the identified fraction in three complementary ways: (1) nucleotide search
> against all of NCBI (Kraken2 core_nt), (2) protein-level search, which recognises distant
> relatives (Kaiju nr_euk), and (3) assembling and binning new genomes (MAGs) from the data
> itself. No method reaches 100 % in soil. The unclassified fraction is reported, not hidden.

## What it does

```
raw FASTQ ─► 0 integrity check (gzip, md5, pair sync, seqkit stats)
           ├► 1 nf-core/taxprofiler 2.0.1
           │     fastp QC ─ low-complexity filter ─ run merging ─ human removal (T2T-CHM13)
           │     ├ Kraken2 + Bracken   NCBI core_nt  → all domains incl. fungi, wheat, human, viruses
           │     ├ Kaiju               NCBI nr_euk   → protein level, sensitive for novel taxa
           │     ├ MetaPhlAn 4.1       marker genes  → bacteria / archaea / eukaryotes
           │     └ Nonpareil coverage, taxpasta tables, Krona, MultiQC
           │         └► 2 sylph  GTDB r232 · Soil MAGs (SMAG) · RefSeq fungi · TARA eukaryotes · IMG/VR viruses
           │         └► 6 HUMAnN 3.9  UniRef90 gene families → KEGG/EC/Pfam/GO, MetaCyc pathways
           ├► 3 competitive mapping to human + wheat genomes (% wheat DNA, % human DNA)
           └► 4 nf-core/mag 5.5.0
                 MEGAHIT ─ MetaBAT2/MaxBin2/CONCOCT/SemiBin2 ─ DAS Tool ─ CheckM2 ─ Tiara
                 GTDB-Tk r232 taxonomy ─ geNomad viruses & plasmids
                 └► 5 nf-core/funcscan 4.0.0  CAZymes (dbCAN) · ARGs · BGCs (antiSMASH) · InterProScan
           ├► 8 N & P cycling genes in reads: DIAMOND vs NCycDB + PCycDB, each hit assigned to
           │     Bacteria / Archaea / Eukaryota / Viruses by Kaiju → per million bacterial read pairs
           └► 9 N & P pathways in bacterial MAGs: dRep catalogue → NCycDB / PCycDB / KOfam (KEGG)
                 → CoverM abundance of every genome in every sample → abundance-weighted gene copies
all ─────► 7 summary tables + R statistics (diversity, PERMANOVA, ANCOM-BC2, MaAsLin2,
             treatment tests on bacterial N and P genes/processes) + figures
```

## Objective: treatment effects on bacterial nitrogen and phosphorus cycling

Bacterial N and P cycling potential is measured three independent ways, and each is tested
for treatment effects at the **gene** level and the **process** level:

| Evidence | Database | Unit | Step |
|---|---|---|---|
| Reads | NCycDB (68 N gene families) and PCycDB v1.1 (139 P gene families) | bacterial hits per million bacterial read pairs | 8 |
| Bacterial MAGs | NCycDB, PCycDB and KOfam (KEGG KOs) | Σ genome relative abundance × gene copies | 9 |
| HUMAnN | KEGG KOs in `config/np_gene_sets.tsv` | copies per million | 6 |

**Processes.**
* Nitrogen: N fixation, nitrification (archaeal and bacterial *amo* kept separate), denitrification,
  DNRA, assimilatory nitrate reduction, anammox, organic N mineralization, NH₄⁺ assimilation.
* Phosphorus: inorganic P solubilization, organic P mineralization, phosphonate degradation and
  synthesis, phosphite oxidation, P transport, P-starvation regulation, polyphosphate metabolism.

The gene-to-process assignments are in `config/ncyc_gene_process.tsv`, `config/pcyc_gene_process.tsv`
and `config/np_gene_sets.tsv`. These are plain tables you can edit.

**Statistics.** The model is `log1p(abundance) ~ [block +] treatment`, with an F-test for treatment,
Benjamini–Hochberg correction, and a Kruskal–Wallis test as a non-parametric check. The effect of each
treatment is reported as % change versus `control`.

**Outputs.**
* `07_summary/stats/np_treatment_*.tsv`: results per evidence line and level.
* `np_treatment_consistency.tsv`: processes significant in several evidence lines.
* `np_reads_domain_share.tsv`: which domain carries each process.
* Figures: log2 fold-change heatmaps and process boxplots.

## Two ways to run

| | HPC with SLURM | One Linux computer |
|---|---|---|
| Launcher | `bash run_pipeline.sh` | `bash run_local.sh` |
| Settings | `config/project.env` | `config/local.env` |
| Samples | all in parallel | one after another, resumable |
| Databases | largest (core_nt, nr_euk) | chosen automatically from the computer's RAM |
| Guide | below; Toubkal (UM6P): **[docs/TOUBKAL.md](docs/TOUBKAL.md)** | **[docs/LOCAL.md](docs/LOCAL.md)** |

Quick start on a workstation (≥ 64 GB RAM):

```bash
bash run_local.sh check        # RAM tier, disk, missing software
bash run_local.sh setup        # Nextflow
bash run_local.sh databases    # download what fits this computer
bash run_local.sh sheets
bash run_local.sh samples      # sample by sample; re-run after any interruption
bash run_local.sh final        # merged tables, MAG catalogue, N/P genomes, statistics
```

## Requirements (HPC)

* A SLURM cluster with **Apptainer/Singularity** and **Java 17+** (all tools run in pinned containers).
  Without system Java, use the conda environment `envs/hpc-tools.yml` (`NF_CONDA_ENV` in project.env).
* Clusters with a short maximum walltime (e.g. 36 h) work: set `SLURM_MAX_WALLTIME`; long jobs re-queue themselves.
* At least one node with **≥ 300 GB RAM** for Kraken2 core_nt (≈ 270 GB) and Kaiju nr_euk (≈ 200 GB).
  If you have none, use `--memory-mapping` for Kraken2 (slow), or use the smaller PlusPFP index (see `docs/DATABASES.md`).
* Storage: about **1 TB for databases** (shared, download once) and **2–4 TB scratch** for 49 soil samples.
* A partition with internet access for the database download and container pulls.

## Quick start

```bash
# 0. get the code on the cluster
git clone <your-repo-url> ~/soil-shotgun-metagenomics && cd ~/soil-shotgun-metagenomics

# 1. edit ONE file: paths, SLURM partitions, node size
nano config/project.env

# 2. install Nextflow (pinned version) into bin/
bash bin/install_nextflow.sh

# 3. download all databases, then build the human+wheat index (resumable, ~0.9 TB, 1–3 days)
bash run_pipeline.sh databases      # needs internet on SLURM_DOWNLOAD_PARTITION

# 4. sample metadata: build the template, fill in 'treatment' (+ block, replicate ...)
python3 bin/make_samplesheets.py --raw-dir "$RAW_DIR" --outdir /tmp/sheets --metadata config/metadata.csv
cp config/metadata_template.csv config/metadata.csv && nano config/metadata.csv

# 5. PILOT: run everything on the one test sample first (put only its FASTQ in RAW_DIR)
bash run_pipeline.sh --dry-run      # shows the sbatch commands
bash run_pipeline.sh                # submits steps 0–7 with dependencies

# 6. then point RAW_DIR at all 49 samples and run again
bash run_pipeline.sh
```

Run single steps with `bash run_pipeline.sh 1 2` and so on. Each Nextflow step uses `-resume`, so a
failed or interrupted run continues from where it stopped.

## Sample names and multiple sequencing runs

`bin/make_samplesheets.py` pairs `*_R1*` / `*_R2*` files, reads the **instrument, run, flowcell and lane
from the first read header** of each file, and writes all the sheets. Files that share a sample ID
(set by `SAMPLE_REGEX`) are treated as separate runs of one library and merged after QC.

* The pilot sample shows why this matters: the provider's `*_hostremoved_*` files come from **run 270
  (flowcell 23M5K2LT3)**, while the raw files come from **run 276 (flowcell 23TVJCLT3)**. They are not
  the same reads before and after filtering.
* The workflow therefore ignores provider-processed files (`EXCLUDE_REGEX`) and does its own documented
  host removal on the raw reads.
* If you also have the raw files of the first run, put them in `RAW_DIR` and set `SAMPLE_REGEX` so both
  runs map to the same sample, for example `'sample_(\d+_\d+)'`.

## Outputs (`OUT_DIR`)

| Folder | Content |
|---|---|
| `00_fastq_check/` | md5, read counts, integrity and pair checks per run |
| `01_taxprofiler/` | MultiQC (`multiqc/multiqc_report.html`), Kraken2/Bracken, Kaiju, MetaPhlAn, **taxpasta** merged tables, Krona, Nonpareil, clean human-free reads |
| `02_sylph/` | genome-level profiles (ANI, abundance) against 5 databases, with taxonomy |
| `03_host_plant/` | % human and % wheat reads per run (MAPQ ≥ 20) |
| `04_mag/` | assemblies, bins, CheckM2, GTDB-Tk, geNomad viruses and plasmids, MultiQC |
| `05_funcscan/` | CAZymes, antibiotic-resistance genes, biosynthetic gene clusters, protein domains |
| `06_humann/joined/` | gene families, KO, EC, Pfam, GO and pathways (CPM) |
| `08_np_reads/` | DIAMOND hits vs NCycDB / PCycDB and per-sample N/P gene counts by domain |
| `09_np_mags/` | dereplicated MAG catalogue, N/P genes per genome, CoverM abundance per sample |
| `07_summary/tables` | tidy tables, including `classification_overview.tsv` (% identified per method) and `kraken2_domains.tsv` |
| `07_summary/figures` | publication figures (PDF + 300 dpi PNG) |
| `07_summary/stats` | PERMANOVA, betadisper, alpha diversity, ANCOM-BC2, MaAsLin2, R sessionInfo |
| `params_used/` | the exact parameter files and database sheet of each run (provenance) |

## Reproducibility for the paper

* Pipelines, Nextflow and every container are pinned by version in `config/project.env`.
* `DB_DIR/MANIFEST.tsv` records the URL, date, size and md5 of every database file.
* `OUT_DIR/params_used/` keeps the parameters of each run; Nextflow reports and traces are in each `pipeline_info/`.
* `docs/METHODS.md` is a draft Methods section with versions and citations. `CITATION.cff` describes this code.
* Deposit raw reads (human reads removed, from `01_taxprofiler/analysis_ready_fastqs`) in ENA/SRA, MAGs in ENA, and archive this repository on Zenodo for a DOI.

## Expected runtimes (49 samples, ~7 M pairs each, rough)

| Step | Wall time |
|---|---|
| Databases | 1–3 days (download speed) |
| 1 taxprofiler | 1–2 days (Kraken2/Kaiju per sample ≈ 0.5–2 h on a big-memory node) |
| 2 sylph | < 2 h |
| 3 host/plant mapping | ≈ 1 h per run |
| 4 mag | 3–7 days (MEGAHIT and binning dominate) |
| 5 funcscan | 2–5 days (InterProScan dominates; set `RUN_INTERPROSCAN=false` to skip) |
| 6 HUMAnN | 4–12 h per sample (translated search) |
| 8 N/P genes in reads | ≈ 1–3 h per sample (DIAMOND blastx, 2 small databases) |
| 9 N/P in MAGs | prepare 6–24 h (KOfamScan); CoverM ≈ 0.5 h per sample |

## Layout

```
config/project.env          all settings (paths, SLURM, versions, containers)
config/local.env            paths for a single Linux computer (run_local.sh)
conf/slurm.config           Nextflow executor + per-process resources (HPC)
conf/local.config           Nextflow settings for one computer
run_pipeline.sh             HPC launcher (SLURM, all samples in parallel)
run_local.sh                one-computer launcher (sample by sample, resumable)
db/                         database download scripts
bin/                        sample sheets, result summariser, Nextflow installer
workflow/00…07_*.sbatch     one script per step (run_pipeline.sh chains them)
analysis/run_analysis.R     statistics and figures
envs/r-analysis.yml         conda environment for the R analysis
docs/                       LOCAL.md, METHODS.md, DATABASES.md, TROUBLESHOOTING.md
```

## License

MIT (see `LICENSE`). The databases and tools have their own licenses and citations (`docs/METHODS.md`).

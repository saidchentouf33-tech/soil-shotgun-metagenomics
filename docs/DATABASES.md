# Reference databases

All databases are installed by `db/download_databases.sh` into `DB_DIR`. Sizes are the download
sizes checked on 2026-11-16. Every file is recorded in `DB_DIR/MANIFEST.tsv` (URL, date, bytes, md5).

| Module | Database (version) | Covers | Download | RAM to use |
|---|---|---|---|---|
| `kraken2` | Kraken2/Bracken **NCBI core_nt** (2025-10-15), Langmead index zone | All of NCBI core nt: bacteria, archaea, **fungi**, **plants incl. wheat**, protists, **animals incl. human**, **viruses** | 264 GB | ~270 GB |
| `kraken2_pluspfp` (optional) | Kraken2 **PlusPFP** (2026-10-22) | RefSeq complete genomes: bacteria, archaea, viruses, plasmids, human, protozoa, fungi, plants | 214 GB | ~220 GB |
| `kaiju` | Kaiju **nr_euk** (2023-05-10) + fungi (2026-09-18) + viruses (2026-09-18) | NCBI nr proteins: bacteria, archaea, viruses, fungi, microbial eukaryotes | 92 GB | ~200 GB |
| `metaphlan` | MetaPhlAn 4.1.1 **mpa_vJun23_CHOCOPhlAnSGB_202403** | Species-level genome bins (bacteria, archaea, eukaryotes) | ~20 GB | 20 GB |
| `sylph` | **GTDB r232**, **SMAG** soil MAG catalogue, **RefSeq fungi** (2025-10-11), **TARA eukaryotic MAGs**, **IMG/VR 4.1** | Genomes incl. ~40,000 soil MAGs, fungi, eukaryotes, viruses | 32 GB | < 30 GB |
| `hosts` | Human **T2T-CHM13v2.0** (FASTA + Bowtie2), wheat **IWGSC RefSeq v2.1** (Ensembl Plants 63) | Host removal and wheat/human quantification | 9 GB | — |
| `hostindex` | minimap2 index human + wheat | Competitive mapping | build | ~80 GB to build |
| `mag` | **GTDB-Tk r232**, **CheckM2** (tool downloader), **geNomad** (1.11.2 downloader) | MAG taxonomy, quality, viruses/plasmids | ~65 GB | 160 GB (GTDB-Tk) |
| `humann` | HUMAnN 3.9 ChocoPhlAn full, **UniRef90** DIAMOND, utility mapping | Gene families, pathways, KO/EC/Pfam/GO | ~40 GB | 64 GB |
| (funcscan) | dbCAN, CARD, AMRFinderPlus, DeepARG, antiSMASH, InterProScan | Downloaded by nf-core/funcscan at first run (`--save_db`) | ~30–100 GB | — |
| `npcycle` | **NCycDB** (NCyc_100, Tu et al. 2019), **PCycDB v1.1** (Zeng et al. 2022), **KOfam** HMM profiles + ko_list (KEGG, current release) | Nitrogen- and phosphorus-cycling gene families including homolog decoys; KEGG KOs for MAG genes | ~2.8 GB | < 8 GB |
| `taxdump` | NCBI taxonomy dump | Names and lineages for taxpasta | 0.08 GB | — |

## Choosing what you can afford

* **Full discovery (recommended):** `all`, which is core_nt + nr_euk + MetaPhlAn + sylph + MAG + HUMAnN.
* **One Linux computer:** `bash run_local.sh databases` chooses `KRAKEN2_DB` (core_nt / pluspfp /
  pluspfp16) and `KAIJU_DB` (nr_euk / progenomes / refseq_ref) from the RAM; see the tier table in
  [LOCAL.md](LOCAL.md). The same variables work on the HPC, e.g.
  `KRAKEN2_DB=pluspfp bash db/download_databases.sh kraken2`.
* **No ≥ 300 GB node:** replace core_nt with `--memory-mapping` in the Kraken2 part of `db_params`
  in `taxprofiler_databases.csv` (it reads from disk; put the DB on fast local SSD), or use Kaiju's
  smaller `refseq` / `progenomes` indexes, and rely more on sylph (5–30 GB RAM) and MAGs.
* **Shared cluster databases:** many HPC centres already host Kraken2, GTDB-Tk and HUMAnN
  databases (for example under `/cvmfs`, `/datasets` or `/shared/db`). Ask your HPC support. You can point
  the paths in `taxprofiler_databases.csv` and `workflow/04_mag.sbatch` to them instead of downloading.

## Why these databases (for the discussion section)

* **Kraken2 core_nt** is the broadest nucleotide reference: the only one here that also contains
  wheat, human, protists and most viral sequences. It is a k-mer exact-match method, so it misses
  divergent soil organisms.
* **Kaiju nr_euk** works at protein level, where sequence conservation is far higher than at DNA
  level. For soil it typically classifies several times more reads than nucleotide methods,
  but mostly at genus or higher ranks.
* **sylph + SMAG** adds ~40,000 genomes assembled from soils worldwide, which are absent from
  RefSeq. It gives ANI-based species detection with very low false-positive rates.
* **MAGs** recover genomes of organisms that are in no database. Mapping reads back to them is
  usually the largest gain in "explained" reads for soil.

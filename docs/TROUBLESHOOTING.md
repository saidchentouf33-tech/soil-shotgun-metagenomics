# Troubleshooting

| Symptom | Fix |
|---|---|
| Kraken2 task killed (exit 137/140) | The node has < 300 GB RAM. Set `SLURM_BIGMEM_PARTITION` correctly, or add `--memory-mapping` before the `;` in the Bracken `db_params` of `DB_DIR/taxprofiler_databases.csv`. |
| Kaiju out of memory | Same as above (needs ~200 GB). Or use the `refseq` Kaiju index instead of `nr_euk`. |
| Containers fail to pull on compute nodes | Pull once on a node with internet: run the step with `-profile apptainer` from a login/transfer node with `NXF_APPTAINER_CACHEDIR` set, or ask HPC support for a proxy. |
| `nextflow: command not found` | `bash bin/install_nextflow.sh` (needs Java 17+: `module load java/17`). |
| `SAMPLE_REGEX does not match` | Edit `SAMPLE_REGEX` in `config/project.env`. Test with `python3 bin/make_samplesheets.py --raw-dir ... --outdir /tmp/x`. |
| funcscan cannot download databases | Compute nodes have no internet. Run step 5 once from a node with internet, or pre-download each database and pass it (`--arg_rgi_db`, `--bgc_antismash_db`, `--cazyme_dbcan_db`, ...) in `workflow/05_funcscan.sbatch`. |
| HUMAnN: MetaPhlAn database version error | `DB_DIR/metaphlan/mpa_latest` must say `mpa_vJun23_CHOCOPhlAnSGB_202403` (the HUMAnN 3.9 / MetaPhlAn 4.1 pair). Re-run `bash db/download_databases.sh metaphlan`. |
| A step failed halfway | Fix the cause and re-run the same `sbatch workflow/0X_*.sbatch`. Nextflow `-resume` reuses finished tasks. |
| Disk quota in `WORK_DIR` | After a step succeeds: `nextflow clean -f -k` in `WORK_DIR`, or delete `WORK_DIR/<pipeline>`. |

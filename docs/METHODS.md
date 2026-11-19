# Draft Methods section

*Adapt to your study. Check versions against `OUT_DIR/*/pipeline_info/software_versions.yml`
and `DB_DIR/MANIFEST.tsv` after the run. Placeholders are in [brackets].*

## Sequencing data processing

Paired-end reads (2 × 151 bp, Illumina [NovaSeq X], [provider]) from [49] soil samples were
checked for file integrity (gzip test, MD5), read-pair synchrony and basic statistics with SeqKit
v2.14.0 [1]. Analyses were orchestrated with Nextflow v26.04.0 [2] using nf-core pipelines [3] with
all software in version-pinned containers (Apptainer).
[If run on a single workstation with `run_local.sh`, replace the database names below with
those in `results/params_used/local_tier.txt` (e.g. Kraken2 PlusPFP-16 2026-10-22 and Kaiju
proGenomes3 2023-05-25), state the computer (CPU cores, RAM), and in the MAG paragraph state
that each sample's reads were mapped to its own assembly for binning (binning_map_mode own).]

**Quality control and host removal.** nf-core/taxprofiler v2.0.1 [4] was used for adapter and
quality trimming with fastp v0.24.0 [5] (minimum length 50 bp) and low-complexity filtering with
BBDuk (entropy 0.3) [6]. Reads from separate sequencing runs of the same library were merged after QC.
Human reads were removed by alignment with Bowtie2 [7] to the T2T-CHM13v2.0 human genome [8].
Metagenome coverage and sequence diversity were estimated with Nonpareil v3.5.5 [9].

**Taxonomic profiling.** Clean reads were classified against NCBI core_nt (Kraken2 index of
2025-10-15) with Kraken2 [10] (confidence 0.05). Species abundances were re-estimated with
Bracken v3.1 [11] (read length 150, threshold 10 reads). Protein-level classification against
NCBI nr_euk (2023-05-10) was performed with Kaiju [12] (greedy mode, 3 mismatches, E ≤ 1e-5), and
marker-gene profiling with MetaPhlAn v4.1.1 [13] (database mpa_vJun23_CHOCOPhlAnSGB_202403).
Profiles were standardised with taxpasta [14]. Genome-level profiling was performed with sylph
v0.9.0 [15] against GTDB r232 [16], the Soil MAG catalogue (SMAG) [17], RefSeq fungi, TARA Oceans
eukaryotic MAGs [18] and IMG/VR 4.1 [19], with taxonomy from sylph-tax v1.9.2.

**Plant and human DNA.** The proportions of wheat and human DNA were quantified by competitive
mapping of raw read pairs with minimap2 v2.31 [20] (`-x sr`) to a combined reference of
T2T-CHM13v2.0 and the wheat IWGSC RefSeq v2.1 genome [21]. Primary alignments with MAPQ ≥ 20 were counted.

**Assembly and binning.** nf-core/mag v5.5.0 [22] was used to assemble each sample with MEGAHIT
[23] (`--presets meta-large`). Reads from all samples of the same treatment group were mapped to each
assembly to compute differential coverage. Binning used MetaBAT2 [24], MaxBin2 [25], CONCOCT [26] and
SemiBin2 [27] (soil model), with refinement by DAS Tool [28]. Bin quality was assessed with CheckM2
[29], and bins were classified as high (≥ 90 % completeness, < 5 % contamination) or medium (≥ 50 %,
< 10 %) quality following MIMAG [30]. Prokaryotic MAGs were classified with GTDB-Tk v2.7.2 [31]
(GTDB r232), and eukaryotic bins were identified with Tiara [32]. Viral and plasmid contigs were
identified with geNomad v1.11.2 [33].

**Functional annotation.** Read-based functional profiles (UniRef90 gene families, MetaCyc
pathways, and regrouped KEGG Orthology, EC, Pfam and GO) were generated with HUMAnN v3.9 [34] and
normalised to copies per million. Contigs ≥ 1,000 bp were screened with nf-core/funcscan v4.0.0 [35]:
genes were predicted with Pyrodigal [36], carbohydrate-active enzymes were annotated with dbCAN [37],
antibiotic-resistance genes with AMRFinderPlus, RGI/CARD, DeepARG, fARGene and ABRicate (summarised
with hAMRonization), biosynthetic gene clusters with antiSMASH [38] and GECCO, and protein domains with
InterProScan [39].

**Nitrogen and phosphorus cycling genes.** Bacterial N- and P-cycling potential was quantified
three ways.

1. **Reads.** Quality-controlled, human-free reads were aligned with DIAMOND v2.2.9 [44] (blastx)
   against NCycDB [45] and PCycDB v1.1 [46]. Hits were kept at ≥ 30 % identity, ≥ 25 amino acids and
   E ≤ 1e-5, using the best hit per read pair. Reads whose best hit was one of the databases' homolog
   (decoy) sequences were discarded. Each read pair was assigned to a domain from its Kaiju
   classification. Bacterial gene abundance was expressed per million bacterially classified read pairs.
2. **MAGs.** MAGs of at least medium quality (CheckM2 completeness ≥ 50 %, contamination ≤ 10 %)
   classified as prokaryotic by GTDB-Tk were dereplicated at 95 % ANI with dRep v4.0.3 [47]. Genes were
   predicted with Pyrodigal and annotated against NCycDB and PCycDB (DIAMOND blastp, ≥ 50 % identity,
   ≥ 70 % query coverage) and with KofamScan v1.3.0 [48] (KEGG KOs above the adaptive score thresholds).
   The relative abundance of each catalogue genome in each sample was estimated with CoverM v0.8.0 [49]
   (minimap2, ≥ 95 % read identity, ≥ 75 % aligned). Community-level potential was computed as the sum
   over bacterial genomes of relative abundance × gene copies.
3. **HUMAnN.** HUMAnN gene families were regrouped to KEGG KOs and filtered to a curated set of N- and
   P-cycling KOs (`config/np_gene_sets.tsv`).

Genes were grouped into processes following NCycDB and PCycDB:
* nitrogen fixation, nitrification, denitrification, DNRA, assimilatory nitrate reduction, anammox,
  and organic N mineralization and ammonium assimilation;
* inorganic P solubilization, organic P mineralization, phosphonate degradation and synthesis,
  phosphite oxidation, P transport, P-starvation regulation and polyphosphate metabolism.

Treatment effects on gene and process abundances were tested with linear models on log(x + 1)
(F-test for treatment, adjusted for block where applicable), with Benjamini–Hochberg correction within
each evidence line and cycle, and Kruskal–Wallis tests as a non-parametric check.

## Statistical analysis

Analyses were done in R v4.4 [40].

* **Alpha diversity:** richness and Shannon index were computed after rarefying counts to the
  smallest library size (vegan [41]).
* **Beta diversity:** we used the Aitchison distance (Euclidean distance of CLR-transformed
  counts, pseudocount 0.5) and Bray–Curtis dissimilarity on relative abundances, visualised by PCoA.
* **Treatment effects:** tested with PERMANOVA (adonis2, 9,999 permutations [, restricted within
  blocks]). Homogeneity of dispersion was tested with betadisper.
* **Taxon filtering:** taxa present at ≥ 0.01 % relative abundance in ≥ 10 % of samples were kept;
  human and wheat reads were analysed separately.
* **Differential abundance:** ANCOM-BC2 [42] with Benjamini–Hochberg correction.
* **Differential pathways:** MaAsLin2 [43] (log transform, BH correction).

## References (abbreviated; complete entries in each tool's CITATIONS)

1. Shen W et al. SeqKit2. *iMeta* 2024.
2. Di Tommaso P et al. Nextflow. *Nat Biotechnol* 2017.
3. Ewels PA et al. nf-core. *Nat Biotechnol* 2020.
4. Stamouli S et al. nf-core/taxprofiler. *bioRxiv* 2023.
5. Chen S. fastp. *iMeta* 2023.
6. Bushnell B. BBTools.
7. Langmead B, Salzberg SL. *Nat Methods* 2012.
8. Nurk S et al. *Science* 2022.
9. Rodriguez-R LM et al. Nonpareil 3. *mSystems* 2018.
10. Wood DE et al. Kraken 2. *Genome Biol* 2019.
11. Lu J et al. Bracken. *PeerJ CS* 2017.
12. Menzel P et al. Kaiju. *Nat Commun* 2016.
13. Blanco-Míguez A et al. MetaPhlAn 4. *Nat Biotechnol* 2023.
14. Beber ME et al. taxpasta. *JOSS* 2023.
15. Shaw J, Yu YW. sylph. *Nat Biotechnol* 2024.
16. Parks DH et al. GTDB. *Nucleic Acids Res* 2022.
17. Ma B et al. Soil MAG catalogue. *Nat Commun* 2023.
18. Delmont TO et al. *Cell Genomics* 2022.
19. Camargo AP et al. IMG/VR v4. *Nucleic Acids Res* 2023.
20. Li H. minimap2. *Bioinformatics* 2018.
21. Zhu T et al. IWGSC RefSeq v2.1. *Plant J* 2021.
22. Krakau S et al. nf-core/mag. *NAR Genom Bioinform* 2022.
23. Li D et al. MEGAHIT. *Bioinformatics* 2015.
24. Kang DD et al. MetaBAT 2. *PeerJ* 2019.
25. Wu YW et al. MaxBin 2.0. *Bioinformatics* 2016.
26. Alneberg J et al. CONCOCT. *Nat Methods* 2014.
27. Pan S et al. SemiBin2. *Bioinformatics* 2023.
28. Sieber CMK et al. DAS Tool. *Nat Microbiol* 2018.
29. Chklovski A et al. CheckM2. *Nat Methods* 2023.
30. Bowers RM et al. MIMAG. *Nat Biotechnol* 2017.
31. Chaumeil PA et al. GTDB-Tk v2. *Bioinformatics* 2022.
32. Karlicki M et al. Tiara. *Bioinformatics* 2022.
33. Camargo AP et al. geNomad. *Nat Biotechnol* 2024.
34. Beghini F et al. HUMAnN 3. *eLife* 2021.
35. Beber ME et al. nf-core/funcscan. *Zenodo*.
36. Larralde M. Pyrodigal. *JOSS* 2022.
37. Zheng J et al. dbCAN3. *Nucleic Acids Res* 2023.
38. Blin K et al. antiSMASH 7. *Nucleic Acids Res* 2023.
39. Jones P et al. InterProScan 5. *Bioinformatics* 2014.
40. R Core Team.
41. Oksanen J et al. vegan.
42. Lin H, Peddada SD. ANCOM-BC2. *Nat Methods* 2024.
43. Mallick H et al. MaAsLin2. *PLoS Comput Biol* 2021.
44. Buchfink B et al. DIAMOND. *Nat Methods* 2021.
45. Tu Q et al. NCycDB. *Bioinformatics* 2019;35:1040–1048.
46. Zeng J et al. PCycDB. *Microbiome* 2022;10.
47. Olm MR et al. dRep. *ISME J* 2017.
48. Aramaki T et al. KofamKOALA. *Bioinformatics* 2020.
49. Aroney STN et al. CoverM. *Bioinformatics* 2025.

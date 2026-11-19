#!/usr/bin/env Rscript
# =============================================================================
# Statistics and figures for the soil shotgun metagenomics study.
#   Rscript analysis/run_analysis.R --results OUT_DIR --metadata config/metadata.csv
#
# Inputs: tables from bin/summarise_results.py (07_summary/tables), taxpasta
# profiles from nf-core/taxprofiler, HUMAnN joined tables.
# Outputs: OUT_DIR/07_summary/{figures,stats}
#
# Every section is independent: a missing input skips that section only.
# Compositional data: diversity is computed at a common (rarefied) depth;
# beta diversity uses the Aitchison distance (CLR); differential abundance
# uses ANCOM-BC2 (bias-corrected, compositional) — see docs/METHODS.md.
# =============================================================================
suppressPackageStartupMessages({
  library(optparse); library(data.table); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(vegan)
})
opt <- parse_args(OptionParser(option_list = list(
  make_option("--results", type = "character"),
  make_option("--metadata", type = "character"),
  make_option("--min_prevalence", type = "double", default = 0.10,
              help = "keep taxa present in at least this fraction of samples [0.10]"),
  make_option("--seed", type = "integer", default = 2026),
  make_option("--gene_sets", type = "character", default = NULL,
              help = "N/P KO gene sets [config/np_gene_sets.tsv next to this script]")
)))
stopifnot(!is.null(opt$results))
if (is.null(opt$gene_sets)) {
  me <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  opt$gene_sets <- file.path(dirname(normalizePath(me)), "..", "config", "np_gene_sets.tsv")
}
set.seed(opt$seed)
R  <- normalizePath(opt$results)
TB <- file.path(R, "07_summary", "tables")
FG <- file.path(R, "07_summary", "figures"); dir.create(FG, recursive = TRUE, showWarnings = FALSE)
ST <- file.path(R, "07_summary", "stats");   dir.create(ST, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_bw(base_size = 11))
save_plot <- function(p, name, w = 8, h = 5) {
  ggsave(file.path(FG, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(FG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}
section <- function(title, expr) {
  message("\n== ", title)
  tryCatch(expr, error = function(e) message("   skipped: ", conditionMessage(e)))
}
rd <- function(f) if (file.exists(f)) fread(f) else stop("missing ", f)

# ---- metadata -----------------------------------------------------------------
meta <- if (!is.null(opt$metadata) && file.exists(opt$metadata)) fread(opt$metadata) else data.table(sample = character())
if (!"treatment" %in% names(meta)) meta[, treatment := NA_character_]
meta[, sample := as.character(sample)]
has_groups <- length(unique(na.omit(meta$treatment))) >= 2
message("metadata: ", nrow(meta), " samples; treatments: ", paste(unique(meta$treatment), collapse = ", "))
add_meta <- function(d) merge(d, meta, by = "sample", all.x = TRUE)

# =============================================================================
# 1. How much of each sample is identified, by method and database
# =============================================================================
section("classification overview", {
  ov <- rd(file.path(TB, "classification_overview.tsv"))
  long <- melt(ov, id.vars = "sample", variable.name = "method", value.name = "pct")
  long[, method := sub("^pct_identified_", "", method)]
  long <- add_meta(long[!is.na(pct)])
  fwrite(long[, .(mean = mean(pct), sd = sd(pct), min = min(pct), max = max(pct), n = .N), by = method],
         file.path(ST, "classification_by_method.tsv"), sep = "\t")
  p <- ggplot(long, aes(method, pct, fill = method)) + geom_boxplot(outlier.shape = NA, alpha = .5) +
    geom_jitter(width = .15, size = 1) + guides(fill = "none") +
    labs(x = NULL, y = "% reads identified", title = "Reads identified by each method / database") +
    coord_flip()
  save_plot(p, "01_classification_by_method", 7, 4)
})

section("domain / kingdom composition (Kraken2)", {
  d <- rd(file.path(TB, "kraken2_domains.tsv"))
  d <- d[database == database[1]]
  d[, `:=`(
    Other_eukaryotes = pmax(pct_Eukaryota - pct_Fungi - pct_Viridiplantae - pct_Metazoa, 0),
    Plants_other = pmax(pct_Viridiplantae - pct_Triticum, 0),
    Animals_nonhuman = pmax(pct_Metazoa - pct_Homo_sapiens, 0))]
  comp <- d[, .(sample, Bacteria = pct_Bacteria, Archaea = pct_Archaea, Fungi = pct_Fungi,
                Wheat_Triticum = pct_Triticum, Other_plants = Plants_other, Human = pct_Homo_sapiens,
                Other_animals = Animals_nonhuman, Protists_other_euk = Other_eukaryotes,
                Viruses = pct_Viruses,
                # reads Kraken2 could only place above domain level (root / "cellular organisms")
                Root_level_only = pmax(pct_classified - pct_Bacteria - pct_Archaea - pct_Eukaryota - pct_Viruses, 0),
                Unclassified = pct_unclassified)]
  fwrite(comp, file.path(ST, "domain_composition.tsv"), sep = "\t")
  long <- add_meta(melt(comp, id.vars = "sample", variable.name = "group", value.name = "pct"))
  p <- ggplot(long, aes(sample, pct, fill = group)) + geom_col(width = .9) +
    scale_fill_brewer(palette = "Paired") +
    labs(x = NULL, y = "% of reads", fill = NULL, title = "Domains and kingdoms detected (Kraken2)") +
    theme(axis.text.x = element_text(angle = 90, vjust = .5, hjust = 1, size = 6))
  if (has_groups) p <- p + facet_grid(~treatment, scales = "free_x", space = "free_x")
  save_plot(p, "02_domain_composition", 12, 5)
  # same without unclassified and bacteria, to see the minor kingdoms
  minor <- long[!group %in% c("Unclassified", "Bacteria")]
  p2 <- ggplot(minor, aes(treatment, pct, fill = treatment)) + geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = .15, size = .8) + facet_wrap(~group, scales = "free_y") + guides(fill = "none") +
    labs(x = NULL, y = "% of reads", title = "Minor kingdoms by treatment")
  save_plot(p2, "03_minor_kingdoms_by_treatment", 10, 7)
  if (has_groups) {
    kw <- minor[!is.na(treatment), .(p_kruskal = kruskal.test(pct ~ factor(treatment))$p.value), by = group]
    kw[, p_adj_BH := p.adjust(p_kruskal, "BH")]
    fwrite(kw, file.path(ST, "minor_kingdoms_kruskal.tsv"), sep = "\t")
  }
})

# =============================================================================
# 2. Wheat and human DNA by alignment (step 3)
# =============================================================================
section("wheat / human mapping", {
  h <- rd(file.path(TB, "host_plant_mapping.tsv"))
  h <- h[, .(reads_total = sum(reads_total), human = sum(human_mapq20), wheat = sum(wheat_mapq20)), by = sample]
  h[, `:=`(pct_human = 100 * human / reads_total, pct_wheat = 100 * wheat / reads_total)]
  h <- add_meta(h)
  fwrite(h, file.path(ST, "wheat_human_mapping.tsv"), sep = "\t")
  p <- ggplot(melt(h, id.vars = c("sample", "treatment"), measure.vars = c("pct_wheat", "pct_human")),
              aes(treatment, value, fill = treatment)) + geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = .15) + facet_wrap(~variable, scales = "free_y") + guides(fill = "none") +
    labs(x = NULL, y = "% of reads (MAPQ >= 20)", title = "Wheat and human DNA (competitive mapping)")
  save_plot(p, "04_wheat_human_mapping", 8, 4)
  if (has_groups) fwrite(h[!is.na(treatment), .(p_kruskal_wheat = kruskal.test(pct_wheat ~ factor(treatment))$p.value)],
                         file.path(ST, "wheat_kruskal.tsv"), sep = "\t")
})

# =============================================================================
# 3. Community structure from taxpasta tables (one analysis per profiler/DB)
# =============================================================================
read_taxpasta <- function(f) {
  x <- fread(f)
  ann <- intersect(names(x), c("taxonomy_id", "name", "rank", "lineage", "id_lineage", "rank_lineage"))
  smp <- setdiff(names(x), ann)
  smp <- smp[vapply(x[, ..smp], is.numeric, logical(1))]
  list(ann = x[, ..ann], counts = as.matrix(x[, ..smp]))
}
community <- function(f) {
  tag <- sub("\\.tsv$", "", basename(f))
  tp <- read_taxpasta(f); M <- tp$counts; A <- tp$ann
  rownames(M) <- A$taxonomy_id
  colnames(M) <- sub("[_.-]?(core_nt|nr_euk|pluspfp16|pluspfp|progenomes|refseq_ref|kaiju_fungi|mpa_vJun23).*$", "", colnames(M))
  # human and wheat are reported separately; they are not soil community members
  drop <- A$taxonomy_id %in% c(9606, 4565) | grepl("^unclassified", A$name %||% "", ignore.case = TRUE)
  M <- M[!drop, , drop = FALSE]
  M <- M[, colSums(M) > 0, drop = FALSE]
  if (ncol(M) < 3) stop("fewer than 3 samples in ", tag)
  rel <- sweep(M, 2, colSums(M), "/")
  keep <- rowMeans(rel > 1e-4) >= opt$min_prevalence
  M <- M[keep, , drop = FALSE]
  message("   ", tag, ": ", nrow(M), " taxa kept, ", ncol(M), " samples")
  S <- data.table(sample = colnames(M)); S <- add_meta(S)

  # alpha diversity at the minimum depth (counts only; MetaPhlAn gives % -> skip)
  is_counts <- all(abs(M - round(M)) < 1e-6)
  if (is_counts) {
    depth <- min(colSums(M))
    rar <- t(rrarefy(t(round(M)), depth))
    S[, `:=`(richness = colSums(rar > 0)[sample], shannon = diversity(t(rar))[sample], depth_used = depth)]
  }
  # beta diversity: Aitchison (CLR, pseudocount 0.5) and Bray-Curtis
  clr <- apply(log(M + 0.5), 2, function(v) v - mean(v))
  D_ait <- dist(t(clr))
  D_bc  <- vegdist(t(sweep(M, 2, colSums(M), "/")), "bray")
  res <- list()
  for (nm in c("aitchison", "bray")) {
    D <- if (nm == "aitchison") D_ait else D_bc
    pc <- cmdscale(D, k = 2, eig = TRUE)
    ev <- round(100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0]), 1)
    P <- data.table(sample = rownames(pc$points), PC1 = pc$points[, 1], PC2 = pc$points[, 2])
    P <- add_meta(P)
    p <- ggplot(P, aes(PC1, PC2, colour = treatment)) + geom_point(size = 2.5) +
      labs(x = paste0("PCoA1 (", ev[1], "%)"), y = paste0("PCoA2 (", ev[2], "%)"),
           title = paste(tag, "-", nm))
    if (has_groups) p <- p + stat_ellipse(level = .68, linetype = 2)
    save_plot(p, paste0("05_pcoa_", tag, "_", nm), 6, 5)
    if (has_groups) {
      md <- as.data.frame(S[match(labels(D), S$sample)])
      ok <- !is.na(md$treatment)
      Dk <- as.dist(as.matrix(D)[ok, ok]); md <- md[ok, , drop = FALSE]
      perm <- how(nperm = 9999)
      if ("block" %in% names(md) && length(unique(na.omit(md$block))) > 1) setBlocks(perm) <- factor(md$block)
      a <- adonis2(Dk ~ treatment, data = md, permutations = perm)
      bd <- permutest(betadisper(Dk, factor(md$treatment)), permutations = 9999)
      res[[nm]] <- data.table(profile = tag, distance = nm, R2 = a$R2[1], F = a$F[1], p_permanova = a$`Pr(>F)`[1],
                              p_betadisper = bd$tab$`Pr(>F)`[1])
    }
  }
  if (length(res)) fwrite(rbindlist(res), file.path(ST, paste0("permanova_", tag, ".tsv")), sep = "\t")
  if (is_counts) {
    fwrite(S, file.path(ST, paste0("alpha_", tag, ".tsv")), sep = "\t")
    if (has_groups) {
      p <- ggplot(melt(S, id.vars = c("sample", "treatment"), measure.vars = c("richness", "shannon")),
                  aes(treatment, value, fill = treatment)) + geom_boxplot(outlier.shape = NA) +
        geom_jitter(width = .15) + facet_wrap(~variable, scales = "free_y") + guides(fill = "none") +
        labs(x = NULL, title = paste0(tag, " alpha diversity (rarefied to ", S$depth_used[1], " reads)"))
      save_plot(p, paste0("06_alpha_", tag), 8, 4)
    }
  }

  # differential abundance: ANCOM-BC2 (needs counts and >= 2 groups)
  if (is_counts && has_groups && requireNamespace("ANCOMBC", quietly = TRUE) && requireNamespace("phyloseq", quietly = TRUE)) {
    sd <- as.data.frame(S[!is.na(treatment)]); rownames(sd) <- sd$sample
    ps <- phyloseq::phyloseq(phyloseq::otu_table(round(M[, sd$sample]), taxa_are_rows = TRUE),
                             phyloseq::sample_data(sd))
    out <- ANCOMBC::ancombc2(data = ps, fix_formula = "treatment", p_adj_method = "BH",
                             prv_cut = opt$min_prevalence, group = "treatment", global = TRUE,
                             struc_zero = TRUE, neg_lb = TRUE, n_cl = 4)
    r <- as.data.table(out$res)
    r <- merge(r, A[, .(taxon = as.character(taxonomy_id), name, rank)], by = "taxon", all.x = TRUE)
    fwrite(r, file.path(ST, paste0("ancombc2_", tag, ".tsv")), sep = "\t")
    if (!is.null(out$res_global)) fwrite(as.data.table(out$res_global), file.path(ST, paste0("ancombc2_global_", tag, ".tsv")), sep = "\t")
  }
}
`%||%` <- function(a, b) if (is.null(a)) b else a

tp_files <- Sys.glob(file.path(R, "01_taxprofiler", "taxpasta", "*.tsv"))
message("\n== community analysis: ", length(tp_files), " taxpasta tables")
for (f in tp_files) section(paste("community", basename(f)), community(f))

# =============================================================================
# 4. Function (HUMAnN pathways), MaAsLin2 by treatment
# =============================================================================
section("HUMAnN pathways", {
  f <- file.path(R, "06_humann", "joined", "pathabundance_cpm_unstratified.tsv")
  x <- rd(f); setnames(x, 1, "pathway")
  colnames(x) <- sub("_Abundance.*$", "", colnames(x))
  x <- x[!pathway %in% c("UNMAPPED", "UNINTEGRATED")]
  m <- as.data.frame(x[, -1]); rownames(m) <- x$pathway
  fwrite(x, file.path(ST, "humann_pathways_cpm.tsv"), sep = "\t")
  if (has_groups && requireNamespace("Maaslin2", quietly = TRUE)) {
    md <- as.data.frame(meta[sample %in% colnames(m) & !is.na(treatment)]); rownames(md) <- md$sample
    Maaslin2::Maaslin2(input_data = t(m[, rownames(md)]), input_metadata = md,
                       output = file.path(ST, "maaslin2_pathways"), fixed_effects = "treatment",
                       normalization = "NONE", transform = "LOG", min_prevalence = opt$min_prevalence,
                       plot_heatmap = TRUE, plot_scatter = FALSE)
  }
})

# =============================================================================
# 5. MAGs and viruses
# =============================================================================
section("MAG summary", {
  m <- rd(file.path(TB, "mag_summary.tsv"))
  m[, phylum := sub(";.*$", "", sub("^.*?p__", "", gtdb_classification))]
  m[gtdb_classification == "" | is.na(gtdb_classification), phylum := "not classified"]
  fwrite(m[, .N, by = .(mimag_tier)], file.path(ST, "mag_tiers.tsv"), sep = "\t")
  p <- ggplot(m[mimag_tier != "low"], aes(reorder(phylum, phylum, length), fill = mimag_tier)) + geom_bar() +
    coord_flip() + labs(x = NULL, y = "MAGs", fill = "MIMAG", title = "Medium/high-quality MAGs by phylum (GTDB r232)")
  save_plot(p, "07_mags_by_phylum", 7, 6)
})

# =============================================================================
# 6. Treatment effects on BACTERIAL nitrogen and phosphorus cycling genes
#    Three independent evidence lines, each tested at gene and process level:
#      reads_NCyc/PCycDB : step 8, bacterial reads per million bacterial read pairs
#      MAGs              : step 9, abundance-weighted gene copies in bacterial MAGs
#      HUMAnN_KO         : step 6, KEGG KOs of config/np_gene_sets.tsv (CPM)
#    Model: log1p(abundance) ~ [block +] treatment; ANOVA F-test for the treatment
#    term (adjusted for block); BH correction within each evidence line x level x cycle.
#    Effect size: back-transformed difference of each treatment vs the reference
#    level ('control' if present, else the first level).
# =============================================================================
np_test <- function(long, value_col, feature_col, label) {
  stopifnot(has_groups)
  d <- add_meta(long)[!is.na(treatment)]
  ref <- if ("control" %in% d$treatment) "control" else sort(unique(d$treatment))[1]
  # complete the sample x feature grid with zeros (absent gene = 0)
  grid <- CJ(sample = unique(d$sample), feature = unique(d[[feature_col]]))
  setnames(d, c(feature_col, value_col), c("feature", "value"))
  d <- d[, .(value = sum(value)), by = .(sample, feature, cycle)]
  cyc <- unique(d[, .(feature, cycle)])
  d <- merge(grid, d[, .(sample, feature, value)], by = c("sample", "feature"), all.x = TRUE)
  d[is.na(value), value := 0]
  d <- merge(merge(d, cyc, by = "feature"), meta, by = "sample")
  d[, treatment := relevel(factor(treatment), ref = ref)]
  use_block <- "block" %in% names(d) && length(unique(na.omit(d$block))) > 1
  res <- d[, {
    if (sum(value > 0) < 3 || length(unique(treatment)) < 2) NULL else {
      f <- if (use_block) log1p(value) ~ factor(block) + treatment else log1p(value) ~ treatment   # treatment tested after block
      m <- lm(f, data = .SD)
      a <- anova(m)
      co <- coef(summary(m)); tr <- grep("^treatment", rownames(co))
      kw <- tryCatch(kruskal.test(value ~ treatment)$p.value, error = function(e) NA_real_)
      c(list(n = .N, prevalence = mean(value > 0), mean_ref = mean(value[treatment == ref]),
             F = a["treatment", "F value"], p_anova = a["treatment", "Pr(>F)"], p_kruskal = kw),
        setNames(as.list(round(100 * (exp(co[tr, 1]) - 1), 2)), paste0("pct_change_", sub("^treatment", "", rownames(co)[tr]), "_vs_", ref)))
    }
  }, by = .(cycle, feature)]
  if (!nrow(res)) stop("no testable features")
  res[, p_adj_BH := p.adjust(p_anova, "BH"), by = cycle]
  res[, evidence := label]
  setorder(res, cycle, p_adj_BH)
  list(res = res, data = d)
}

np_plots <- function(d, res, label, level) {
  sig <- res[p_adj_BH < 0.05, feature]
  # log2 fold change of each treatment's mean vs the reference level -> heatmap
  ref <- levels(d$treatment)[1]
  h <- d[, .(m = mean(value)), by = .(feature, cycle, treatment)]
  h <- merge(h, h[treatment == ref, .(feature, m_ref = m)], by = "feature")
  h <- h[treatment != ref][, lfc := log2((m + 1e-6) / (m_ref + 1e-6))]
  lim <- max(1, quantile(abs(h$lfc), .98, na.rm = TRUE))
  h[, lab := ifelse(feature %in% sig, paste0(feature, " *"), feature)]
  p <- ggplot(h, aes(treatment, lab, fill = pmax(pmin(lfc, lim), -lim))) + geom_tile() +
    geom_text(aes(label = sprintf("%.2f", lfc)), size = 2.5) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim)) +
    facet_grid(cycle ~ ., scales = "free_y", space = "free_y") +
    labs(x = NULL, y = NULL, fill = paste0("log2 FC vs\n", ref), title = paste0(label, " - ", level, "  (* BH-adjusted p < 0.05)")) +
    theme(axis.text.y = element_text(size = if (level == "gene") 5 else 8))
  save_plot(p, paste0("08_np_heatmap_", label, "_", level), 7, if (level == "gene") 14 else 6)
  if (level == "process") {
    p2 <- ggplot(d, aes(treatment, value, fill = treatment)) + geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = .15, size = .8) + facet_wrap(cycle ~ feature, scales = "free_y") + guides(fill = "none") +
      labs(x = NULL, y = "abundance", title = paste(label, "- bacterial N and P processes"))
    save_plot(p2, paste0("09_np_process_boxplots_", label), 14, 10)
  }
}

np_sources <- list()
section("N/P genes in bacterial reads (NCycDB / PCycDB)", {
  x <- rd(file.path(TB, "np_reads_long.tsv"))[domain == "Bacteria"]
  # 'Intracellular P metabolism' (nucleotide, glycolysis genes) is reported but not a P-cycling process
  np_sources$reads <- list(long = x, value = "per_million_bacterial_pairs")
  # domain split: what share of each process is bacterial vs archaeal etc.
  y <- rd(file.path(TB, "np_reads_long.tsv"))
  dom <- y[, .(pairs = sum(pairs)), by = .(cycle, process, domain)][, share := pairs / sum(pairs), by = .(cycle, process)]
  fwrite(dom, file.path(ST, "np_reads_domain_share.tsv"), sep = "\t")
  p <- ggplot(dom, aes(process, share, fill = domain)) + geom_col() + coord_flip() + facet_wrap(~cycle, scales = "free_y") +
    labs(x = NULL, y = "share of gene hits", title = "Which domain carries each N/P process (reads, Kaiju taxonomy)")
  save_plot(p, "08_np_domain_share", 10, 6)
  np_sources <<- np_sources
})
section("N/P genes in bacterial MAGs", {
  x <- rd(file.path(TB, "np_mag_community.tsv"))[domain == "Bacteria"]
  for (src in unique(x$source)) np_sources[[paste0("MAG_", src)]] <- list(long = x[source == src], value = "abundance_weighted_copies")
  np_sources <<- np_sources
})
section("N/P KEGG KOs from HUMAnN", {
  f <- file.path(R, "06_humann", "joined", "ko_cpm_unstratified.tsv")
  x <- rd(f); setnames(x, 1, "ko")
  colnames(x) <- sub("_Abundance.*$", "", colnames(x))
  sets <- fread(opt$gene_sets)
  long <- melt(x[ko %in% sets$ko], id.vars = "ko", variable.name = "sample", value.name = "cpm")
  long <- merge(long, sets[ko != "NA", .(ko, cycle, process, gene)], by = "ko", allow.cartesian = TRUE)
  np_sources$HUMAnN_KO <- list(long = long[, sample := as.character(sample)], value = "cpm")
  np_sources <<- np_sources
})
if (length(np_sources) && has_groups) {
  all_res <- list()
  for (nm in names(np_sources)) {
    s <- np_sources[[nm]]
    for (level in c("process", "gene")) section(paste("N/P test", nm, level), {
      long <- copy(s$long)
      long <- long[!(cycle == "P" & process == "Intracellular P metabolism") | level == "gene"]
      out <- np_test(long, s$value, level, nm)
      fwrite(out$res, file.path(ST, paste0("np_treatment_", nm, "_", level, ".tsv")), sep = "\t")
      np_plots(out$data, out$res, nm, level)
      all_res[[paste(nm, level)]] <- out$res[, level := level]
      all_res <<- all_res
    })
  }
  if (length(all_res)) {
    comb <- rbindlist(all_res, fill = TRUE)
    fwrite(comb, file.path(ST, "np_treatment_all_evidence.tsv"), sep = "\t")
    # consistency across evidence lines: processes significant in >= 2 lines
    cons <- comb[level == "process", .(n_lines = .N, n_sig = sum(p_adj_BH < 0.05), min_padj = min(p_adj_BH)), by = .(cycle, feature)]
    fwrite(cons[order(-n_sig, min_padj)], file.path(ST, "np_treatment_consistency.tsv"), sep = "\t")
  }
}

writeLines(capture.output(sessionInfo()), file.path(ST, "R_sessionInfo.txt"))
message("\nFigures: ", FG, "\nStatistics: ", ST)

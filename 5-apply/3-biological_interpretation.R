# ============================================================================
# Script 3 - Biological interpretation of the scDARI-inferred LUAD regulon
# ============================================================================
#
# 1. Objective
# ------------
# Scripts 1-2 apply scDARI to the LUAD scRNA-seq data (GSE353299) and retain,
# after an objective dynamics-based quality control, 94 TF -> TG regulatory
# pairs (72 TFs, 42 TGs; 114 unique genes). This script asks whether those
# genes are systematically associated with LUAD / cancer / lung-epithelial /
# immune biology. A coherent functional and clinical signal indicates that the
# inferred pairs are not arbitrary and supports the value of the scDARI
# dynamics model.
#
# 2. Scope and interpretation limits
# ----------------------------------
# - Enrichment provides pathway-level biological plausibility only. It does not
#   prove any individual TF -> TG edge, nor that the dynamics model is superior
#   to other methods.
# - All 94 retained pairs are used as-is. No result-driven (cherry-picking)
#   selection is made; every rule is fixed before seeing the results and
#   applied identically to all terms.
# - The survival analysis is a univariate expression-vs-OS association. Genes
#   are described as "survival-associated", not as independent prognostic or
#   predictive factors (the latter require multivariable adjustment).
#
# 3. Workflow
# -----------
# Part 0  Global configuration, package loading, safe-run wrapper.
# Part 1  Load the 94 pairs; build TF / TG / union gene sets.
# Part 2  Robust SYMBOL -> ENTREZID mapping with an ALIAS fallback.
# Part 3  Multi-database ORA: GO (BP/CC/MF), KEGG, Reactome, Hallmark; GO
#         terms are simplified; significant terms pass one strict filter.
# Part 4  Assign significant terms to pre-defined themes by fixed keyword
#         rules; pick one representative per theme; define focus themes.
# Part 5  Enrichment bubble plot of the focus pathway representatives.
# Part 6  Independent TCGA-LUAD cohort: per-gene RMST survival tests,
#         Kaplan-Meier curves, and a survival-linked regulon summary.
# Part 7  TF -> TG directed regulatory network with evidence-tier outlines.
# Part 8  Gene-pathway cnet: which genes drive which focus pathways, with the
#         same evidence-tier outlines.
#
# 4. Statistical methods and metrics
# ----------------------------------
# 4.1 Over-representation analysis (ORA). Under the null that the input genes
# are drawn randomly from the background, the number of input genes landing in
# a pathway follows a hypergeometric distribution. With
#   N = number of background genes, K = background genes in the pathway,
#   n = number of input genes,    k = input genes in the pathway (Count),
# P(X = i) = C(K,i) C(N-K, n-i) / C(N, n),
# one-sided p = P(X >= k). The background is the full org.Hs.eg.db genome.
#   GeneRatio = k/n, BgRatio = K/N,
#   FoldEnrichment = (k/n)/(K/N); > 1 means enriched, larger = stronger.
# p values are adjusted across terms with Benjamini-Hochberg (BH):
# for ordered p_(1) <= ... <= p_(m), q_(i) = min_{j>=i} (m/j) p_(j).
# A term is retained only when Count >= 5 and pvalue, p.adjust, qvalue are all
# non-NA and strictly below 0.05.
#
# 4.2 Dynamics context (computed in Script 2; this script only consumes the
# output). The continuous two-dimensional ODE for a pair is
#   dx/dt = c2 rho(x) S(vj),   dy/dt = c1 (vi - vj),
# where x = TFE, y = TGE, c1 = R alpha1, c2 = R alpha2, and
#   Hill(z; u1, u2) = z^u2 / (u1 + z^u2) in (0,1), vi = Hill(x), vj = Hill(y).
# At the interior equilibrium vi = vj = v~, the Jacobian J has trace tr(J) and
# determinant det(J); the discriminant Delta = tr(J)^2 - 4 det(J) classifies
# the equilibrium: Delta < 0 stable focus (complex eigenvalues), Delta >= 0
# stable node (real eigenvalues). The continuous outcome is "converged" when a
# smooth trajectory reaches the equilibrium. The importance score
#   IS = (nrmse_tfe_r + nrmse_tge_r + cor_tfe_r + cor_tge_r + pGRN_IS) / 5,
# where the _r entries are percentile ranks across candidate pairs in (0,1]
# (closer to 1 = better fit); larger IS = stronger overall evidence.
#
# 4.3 Restricted mean survival time (RMST). With survival function S(t),
#   RMST(tau) = integral_0^tau S(t) dt,
# the mean survival time over [0, tau]; tau is the 85th percentile of follow-up
# time. The two expression groups (split at the within-gene median) are compared
# by RMST, which does not assume proportional hazards. The effect ratio
#   RMST ratio = RMST(High) / RMST(Low); < 1 means shorter mean survival in
# the high-expression group (high expression adverse). A log-rank test on the
# Kaplan-Meier estimate S_hat(t) = prod_{t_i<=t} (1 - d_i/n_i) is reported
# alongside. RMST p values are additionally BH-adjusted across all tested
# genes to separate robust (FDR < 0.05) from nominal associations.
#
# 5. Reproducibility
# ------------------
# Global seed 123; all thresholds are fixed in the configuration block; every
# intermediate table and figure is written to disk. Figures are 300 dpi PNG
# with English labels. R 4.4.x, multi-core server; data.table is used for
# efficient, vectorised processing.
# ============================================================================


# ============================================================================
# Part 0: Global configuration
# ============================================================================

# 0.1 Global random seed. Fixed at 123 so that stochastic steps (graph layouts,
#     resampling) are reproducible.
GLOBAL_SEED <- 123
set.seed(GLOBAL_SEED)

# 0.2 Working directory. Common root shared with Scripts 1-2; this is the only
#     line that needs editing when moving to another machine.
wd <- "/mnt/i/scDARI_Paper/5-apply"
setwd(wd)

# 0.3 Input path. Main input is the RDS of the final 94 pairs produced by
#     Script 2 (under the summary directory).
file_metrics <- "./dynamics_fit_analysis/summary/metrics_df.RDS"

# 0.4 Output root and sub-directories, created recursively if missing.
out_root     <- "./biological_interpretation"
out_tables   <- file.path(out_root, "tables")    # intermediate tables (CSV/RDS)
out_figures  <- file.path(out_root, "figures")   # all figures (PNG, 300 dpi)
dir.create(out_root,  recursive = TRUE, showWarnings = TRUE)
dir.create(out_tables,  recursive = TRUE, showWarnings = TRUE)
dir.create(out_figures, recursive = TRUE, showWarnings = TRUE)

# 0.5 Key analysis parameters, collected in one list for consistent reuse.
cfg <- list(
  p_cutoff  = 0.05,  # significance threshold; pvalue, p.adjust, qvalue all < 0.05
  q_cutoff  = 0.05,  # q-value threshold passed to the enrich* functions
  min_count = 5,     # minimum hit count (Count >= 5) for stable statistics
  minGSSize = 5,     # minimum gene-set size, aligned with the Count threshold
  dpi       = 300,   # figure resolution
  ncores    = max(1, parallel::detectCores(logical = FALSE) - 1)
)

# 0.6 Install (if missing) and load the required packages.
cran_pkgs <- c("data.table", "ggplot2", "ggrepel", "msigdbr",
               "igraph", "tidygraph", "ggraph", "survival", "survminer",
               "stringr", "survRM2")
bioc_pkgs <- c("clusterProfiler", "ReactomePA", "org.Hs.eg.db",
               "GO.db", "AnnotationDbi", "DOSE")

# Ensure BiocManager is present before installing Bioconductor packages.
if (!requireNamespace("BiocManager", quietly = FALSE)) install.packages("BiocManager")

# Install only the missing CRAN packages; installed packages are skipped.
miss_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1),
                               quietly = FALSE)]
if (length(miss_cran) > 0) install.packages(miss_cran)

# Install only the missing Bioconductor packages; update = FALSE avoids upgrades.
miss_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1),
                               quietly = FALSE)]
if (length(miss_bioc) > 0) BiocManager::install(miss_bioc, update = FALSE)

# Log the source and version of every package, then remove temporary variables.
for (p in c(cran_pkgs, bioc_pkgs)) message(sprintf(
  "[%s] %s version %s",
  if (p %in% bioc_pkgs) "Bioconductor" else "CRAN",
  p, packageVersion(p)
)); rm(cran_pkgs, bioc_pkgs, miss_cran, miss_bioc)
# [CRAN] data.table version 1.18.6.1
# [CRAN] ggplot2 version 4.0.3
# [CRAN] ggrepel version 0.9.8
# [CRAN] msigdbr version 26.1.1
# [CRAN] igraph version 2.0.3
# [CRAN] tidygraph version 1.3.1
# [CRAN] ggraph version 2.2.2
# [CRAN] survival version 3.8.3
# [CRAN] survminer version 0.5.1
# [CRAN] stringr version 1.6.0
# [CRAN] survRM2 version 1.0.4
# [Bioconductor] clusterProfiler version 4.10.1
# [Bioconductor] ReactomePA version 1.50.0
# [Bioconductor] org.Hs.eg.db version 3.20.0
# [Bioconductor] GO.db version 3.20.0
# [Bioconductor] AnnotationDbi version 1.68.0
# [Bioconductor] DOSE version 4.0.1

# Load each package.
library(data.table)
library(ggplot2)
library(ggrepel)
library(clusterProfiler)
library(org.Hs.eg.db)
library(GO.db)
library(AnnotationDbi)
library(DOSE)
library(ReactomePA)
library(msigdbr)
library(tidygraph)
library(ggraph)
library(igraph)
library(survival)
library(survminer)
library(stringr)
library(survRM2)

# Timing + error-handling wrapper. It reports elapsed time and ensures that a
# single failed step (e.g. an online ORA call) does not stop the whole script.
# Usage: run_safe("label", { expr }); returns list(ok, value, secs).
run_safe <- function(label, expr) {
  t <- Sys.time()
  res <- tryCatch(
    list(ok = TRUE, value = force(expr)),
    error = function(e) {
      message("  [warning] ", label, " failed: ", conditionMessage(e))
      list(ok = FALSE, value = NULL)
    }
  )
  message(sprintf("[%s] elapsed %.2f secs", label,
                  as.numeric(Sys.time() - t, units = "secs")))
  res
}


# ============================================================================
# Part 1: Load the metrics table and build the gene sets
# ============================================================================
message("\n========== Part 1: load pairs and build gene set ==========")

# 1.1 Load the 94 pairs retained after the dynamics QC in Script 2 (single RDS).
metrics_df <- readRDS(file_metrics)
setDT(metrics_df)

# 1.2 Defensive check: fail immediately if the required columns are missing.
stopifnot(all(c("pair", "TF", "TG") %in% names(metrics_df)))
message("Number of regulatory pairs: ", nrow(metrics_df))
# Number of regulatory pairs: 94

# 1.3 Extract the TF and TG vectors and their union. A TF can regulate several
#     TGs, so the number of unique TFs is smaller than the number of pairs.
tf_vec <- unique(metrics_df$TF)
tg_vec <- unique(metrics_df$TG)
gene_symbols <- unique(c(tf_vec, tg_vec))
message("Unique TF: ", length(tf_vec), " | unique TG: ", length(tg_vec),
        " | union gene set: ", length(gene_symbols))
# Unique TF: 72 | unique TG: 42 | union gene set: 114

# 1.4 Save the gene list with the role (TF or TG) of every gene.
fwrite(
  data.table(gene = gene_symbols,
             role = ifelse(gene_symbols %in% tf_vec, "TF", "TG")),
  file.path(out_tables, "gene_set.csv")
)


# ============================================================================
# Part 2: Robust SYMBOL -> ENTREZID mapping
# ============================================================================
message("\n========== Part 2: gene ID mapping ==========")

# 2.1 Primary mapping with clusterProfiler::bitr. Any unmapped legacy symbol 
#     is recovered via the ALIAS fallback in 2.2.
bit <- bitr(gene_symbols, fromType = "SYMBOL", toType = "ENTREZID",
            OrgDb = org.Hs.eg.db)
# 'select()' returned 1:1 mapping between keys and columns
# Warning message:
# In bitr(gene_symbols, fromType = "SYMBOL", toType = "ENTREZID",  :
#   0.88% of input gene IDs are fail to map...

setDT(bit)

# 2.2 ALIAS fallback. A legacy symbol may have been renamed and missed by the
#     primary mapping; first identify the symbols not yet covered.
unmapped <- setdiff(gene_symbols, bit$SYMBOL)
message("Unmapped after primary bitr: ", length(unmapped))
# Unmapped after primary bitr: 1

if (length(unmapped) > 0) print(unmapped)
# [1] "KIAA1522"

if (length(unmapped) > 0) {
  alias_hit <- AnnotationDbi::select(org.Hs.eg.db, keys = unmapped,
                                     keytype = "ALIAS",
                                     columns = c("ENTREZID", "SYMBOL"))
  alias_hit <- as.data.table(alias_hit)[!is.na(ENTREZID)]
  if (nrow(alias_hit) > 0) {
    # Keep the original input symbol (the ALIAS), not the current name, so the
    # legacy symbol is marked as mapped to the correct ENTREZID.
    alias_dt <- unique(data.table(SYMBOL = alias_hit$ALIAS,
                                 ENTREZID = as.character(alias_hit$ENTREZID)))
    bit <- unique(rbind(bit, alias_dt))
  }
}

# 2.3 De-duplicate and report: one SYMBOL keeps one ENTREZID to avoid double
# counting.
bit <- unique(bit[, .(SYMBOL, ENTREZID = as.character(ENTREZID))])
final_unmapped <- setdiff(gene_symbols, bit$SYMBOL)
message("Mapped: ", nrow(bit), " | still unmapped: ", length(final_unmapped),
        if (length(final_unmapped) > 0)
          paste0(" (", paste(final_unmapped, collapse = ","), ")") else "")
# Mapped: 114 | still unmapped: 0

fwrite(bit, file.path(out_tables, "id_mapping.csv"))

# De-duplicated ENTREZID vector for ORA; keep the SYMBOL->ENTREZID table for cnet.
entrez_vec <- unique(bit$ENTREZID)
sym2eg <- bit


# ============================================================================
# Part 3: Multi-database over-representation analysis (ORA)
# ============================================================================
message("\n========== Part 3: multi-database ORA ==========")

# Method: ORA tests whether the fraction of input genes in a term is higher than
# expected from the background, using a hypergeometric test with BH correction.
# The background is the full org.Hs.eg.db genome (the clusterProfiler default),
# which supports cross-study comparison. False positives are controlled by
# requiring pvalue, p.adjust and qvalue all non-NA and below 0.05, with
# Count >= 5 (the unified filter is applied in 3.6).

# Store the enrichResult of every database for later plotting and summarising.
enrich_res <- list()

# 3.1 GO: one call with ont="ALL" returns BP/CC/MF, distinguished by the
# ONTOLOGY column.
r <- run_safe("GO(BP/CC/MF)", {
  enrichGO(
    gene = entrez_vec, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "ALL",
    pvalueCutoff = cfg$p_cutoff, qvalueCutoff = cfg$q_cutoff,
    minGSSize = cfg$minGSSize, pAdjustMethod = "BH", readable = TRUE
  )
})
# [GO(BP/CC/MF)] elapsed 78.97 secs

if (r$ok) {
  go_raw <- r$value
  # GO yields many highly correlated fine-grained terms; simplify merges
  # redundant terms objectively from the GO structure and semantic similarity
  # (Wang measure), cutoff 0.7, keeping the smallest p.adjust per cluster.
  go_simp <- clusterProfiler::simplify(go_raw, cutoff = 0.7, by = "p.adjust",
                                      select_fun = min, measure = "Wang")
  enrich_res$GO <- go_simp
}

# 3.2 KEGG pathways (online call; a failure is caught by run_safe).
r <- run_safe("KEGG", {
  setReadable(enrichKEGG(
    gene = entrez_vec, organism = "hsa",
    pvalueCutoff = cfg$p_cutoff, qvalueCutoff = cfg$q_cutoff,
    minGSSize = cfg$minGSSize, pAdjustMethod = "BH"),
    OrgDb = org.Hs.eg.db, keyType = "ENTREZID"
  )
})
# Reading KEGG annotation online: "https://rest.kegg.jp/link/hsa/pathway"...
# Reading KEGG annotation online: "https://rest.kegg.jp/list/pathway/hsa"...
# [KEGG] elapsed 96.71 secs

if (r$ok) enrich_res$KEGG <- r$value

# 3.3 Reactome: a major manually curated pathway database.
r <- run_safe("Reactome", {
  enrichPathway(
    gene = entrez_vec, organism = "human", pvalueCutoff = cfg$p_cutoff,
    readable = TRUE, minGSSize = cfg$minGSSize, pAdjustMethod = "BH"
  )
})
# [Reactome] elapsed 29.41 secs

if (r$ok) enrich_res$Reactome <- r$value

# 3.4 MSigDB Hallmark: the hallmark gene sets widely used in cancer research.
# The hallmark term2gene table is generated by this script:
#   - if the local cache exists, it is read directly;
#   - otherwise msigdbr fetches the Hallmark (H) collection online, it is shaped
#     into term/gene columns and cached, after which it can be reused offline.
r <- run_safe("MSigDB_Hallmark", {
  file_hallmark <- "./biological_interpretation/hallmark_term2gene.rds"
  if (!file.exists(file_hallmark)) {
    t2g <- unique(msigdbr::msigdbr(
      species = "Homo sapiens", collection = "H"
    )[, c("gs_name", "ncbi_gene")])
    names(t2g) <- c("term", "gene")
    saveRDS(t2g, file_hallmark)
  }
  t2g <- readRDS(file_hallmark)  # two columns: term (set name), gene (Entrez ID)
  stopifnot(all(c("term", "gene") %in% names(t2g)))
  eh <- enricher(entrez_vec, TERM2GENE = t2g, pvalueCutoff = cfg$p_cutoff,
                 minGSSize = cfg$minGSSize, pAdjustMethod = "BH")
  setReadable(eh, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
})
# [MSigDB_Hallmark] elapsed 0.24 secs

if (r$ok) enrich_res$Hallmark <- r$value

saveRDS(enrich_res, file.path(out_root, "enrich_results.rds"))

# 3.5 Export every database result as a CSV, for reuse and manual inspection.
raw_tables <- list()
for (db in names(enrich_res)) {
  raw_tables[[db]] <- as.data.table(enrich_res[[db]]@result)
  fwrite(raw_tables[[db]], file.path(out_tables, paste0("ORA_raw_", db, ".csv")))
}

# 3.6 Combine all databases and apply the pre-specified strict filter:
#   (a) Count >= 5;
#   (b) pvalue, p.adjust and qvalue are all strictly below 0.05;
#   (c) any term with one of these three statistics missing is removed.
all_list <- lapply(names(enrich_res), function(db) {
  dt <- as.data.table(enrich_res[[db]]@result)
  dt[, source := db]  # source column: which database the term comes from
  dt
})
all_dt <- rbindlist(all_list, fill = TRUE)

# First remove terms with any of the three key statistics missing.
all_dt <- all_dt[!is.na(pvalue) & !is.na(p.adjust) & !is.na(qvalue)]
# Then apply the Count threshold and the three-way significance filter.
all_dt <- all_dt[Count >= cfg$min_count]
all_dt <- all_dt[pvalue < cfg$p_cutoff & p.adjust < cfg$p_cutoff &
                   qvalue < cfg$p_cutoff]
setcolorder(all_dt, c("source", setdiff(names(all_dt), "source")))
setorder(all_dt, source, p.adjust)

# Report the number of retained terms per database.
message("Strictly significant terms by source:");
for (db in names(enrich_res)) {
  message(sprintf("%-9s %d", db, nrow(all_dt[source == db])))
}
# Strictly significant terms by source:
# GO        93
# KEGG      30
# Reactome  30
# Hallmark  3

fwrite(all_dt, file.path(out_tables, "ORA_all_summary.csv"))
message("Total strictly significant terms (Count >= 5): ", nrow(all_dt))
# Total strictly significant terms (Count >= 5): 156


# ============================================================================
# Part 4: Objective theme assignment and focus representatives
# ============================================================================
message("\n========== Part 4: objective theme assignment ==========")

# Purpose: ORA returns many significant terms, often redundant subdivisions of
# the same process. To de-duplicate and organise the narrative objectively,
# pre-specified rules are used:
#   1. an ordered set of keyword regexes maps each term's Description to the
#      first matching theme (specificity-first ordering; applied identically to
#      every term);
#   2. within each theme, one representative is chosen solely by statistics
#      (ascending p.adjust, then descending Count and FoldEnrichment), with no
#      manual term selection;
#   3. focus themes are those directly tied to the core question (LUAD / cancer
#      / lung epithelium / immunity); their list is fixed in advance. Non-focus
#      terms are not removed and remain fully visible in ORA_all_summary.csv.
# Objectivity: no post hoc selection of specific genes or terms is made; the
# results are determined by fixed rules and statistics, hence reproducible and
# auditable rather than cherry-picked.

# 4.1 Theme keyword rules (the first match in order is assigned).
theme_rules <- list(
  "Hallmark: inflammatory / NF-kB" =
    "hallmark.*(tnf|nfkb|inflam)",
  "Hallmark: MYC proliferation" =
    "hallmark.*myc",
  "Hallmark: other programs" =
    "hallmark",
  "PD-1 / PD-L1 checkpoint" =
    "pd-l1|pd-1|checkpoint",
  "p53 tumor suppressor" =
    "p53",
  "Cancer / carcinogenesis" =
    "cancer|carcinoma|carcinogenesis|tumor|tumour|neoplasm|viral process|viral carcinogenesis",
  "Infection / other disease" =
    "infection|addiction|atherosclerosis|hepatitis|hiv|sarcoma|pertussis|measles|chagas|yersinia|fatty liver|kaposi|papillomavirus|amphetamine|herpes",
  "Innate immunity / inflammation" =
    "innate|inflam|toll|myd88|cytokine|interleukin|tnf|nf-kb|nfkb|myeloid|neutrophil|macrophage|efferocytosis",
  "Adaptive immunity / hematopoiesis" =
    "t cell|b cell|lymphocyte|leukocyte|hemopoiesis|hematopoiesis|th17|osteoclast|immune",
  "Epithelial / gland morphogenesis" =
    "epithelial|gland|morphogenesis of epithelium",
  "Stem cell / development / differentiation" =
    "stem cell|development|differentiat|embryon|hox|adipogenesis|cell fate|morphogenesis",
  "Cell cycle / mitosis" =
    "cell cycle|mitotic|mitosis|spindle|segregation|dna replication|nuclear division|proliferation|cell number",
  "DNA damage / repair / radiation" =
    "dna damage|dna repair|double-strand|recombination|radiation|ionizing|uv response|telomere|break repair",
  "Chromatin / chromosome organization" =
    "chrom|chromatin|nucleosome|histone|dna binding|protein-dna|promoter|helicase|swi/snf|cohesion|acting on dna|organelle organization|nuclear matrix|nuclear periphery",
  "Transcription / RNA processing" =
    "transcription|rna polymerase|rna splicing|mrna|gene expression",
  "Apoptosis / autophagy" =
    "apoptos|cell death|autophagy|programmed cell death",
  "Cell adhesion / migration" =
    "adhesion|junction|migration|motility|extracellular matrix|cell-cell",
  "Signal transduction / receptor" =
    "signal|mapk|ras|receptor|phosphorylation|steroid hormone|estrogen",
  "Senescence" =
    "senescence|aging",
  "Metabolism" =
    "metabolic|metabolism|catabolic|nitric oxide",
  "General cellular process" =
    "circadian|rhythm|transport|localization|stress|stimulus|xenobiotic|response|atp"
)

# 4.2 Scalar function that assigns one Description to a theme (the vectorised
# call is applied below).
assign_theme <- function(desc) {
  d <- tolower(desc)
  for (nm in names(theme_rules)) {
    if (grepl(theme_rules[[nm]], d)) return(nm)
  }
  NA_character_
}

# Copy the strictly filtered terms and append the theme column.
theme_dt <- copy(all_dt)
theme_dt[, theme := vapply(Description, assign_theme, character(1),
                           USE.NAMES = FALSE)]

# Defensive self-check: every filtered term should be covered by a theme.
if (sum(is.na(theme_dt$theme)) > 0) {
  warning("there are unassigned terms; please extend theme_rules")
  print(theme_dt[is.na(theme), .(source, Description)])
}

# 4.3 Within each theme, order by statistics and keep the single representative.
setorder(theme_dt, theme, p.adjust, -Count, -FoldEnrichment)
theme_rep <- theme_dt[, .SD[1], by = theme]
message("Number of covered themes: ", nrow(theme_rep))
# Number of covered themes: 19

# 4.4 Pre-specified focus theme list, tied to the core question. Keep only focus
#     themes that have a representative and order them as below for stable plots.
focus_themes <- c(
  "Hallmark: inflammatory / NF-kB",
  "Hallmark: MYC proliferation",
  "Hallmark: other programs",
  "PD-1 / PD-L1 checkpoint",
  "p53 tumor suppressor",
  "Cancer / carcinogenesis",
  "Innate immunity / inflammation",
  "Adaptive immunity / hematopoiesis",
  "Epithelial / gland morphogenesis",
  "Stem cell / development / differentiation",
  "Cell cycle / mitosis",
  "Senescence"
)
focus_dt <- theme_rep[theme %in% focus_themes]
focus_dt[, theme := factor(theme, levels = focus_themes)]
setorder(focus_dt, theme)
focus_dt[, theme := as.character(theme)]
message("Number of focus theme representatives: ", nrow(focus_dt))
# Number of focus theme representatives: 12

print(focus_dt[, c("theme", "Description")])
#                                         theme                                            Description
#                                        <char>                                                 <char>
#  1:            Hallmark: inflammatory / NF-kB                       HALLMARK_TNFA_SIGNALING_VIA_NFKB
#  2:               Hallmark: MYC proliferation                                HALLMARK_MYC_TARGETS_V1
#  3:                  Hallmark: other programs                                HALLMARK_UV_RESPONSE_DN
#  4:                   PD-1 / PD-L1 checkpoint PD-L1 expression and PD-1 checkpoint pathway in cancer
#  5:                      p53 tumor suppressor                     Transcriptional Regulation by TP53
#  6:                   Cancer / carcinogenesis                                          viral process
#  7:            Innate immunity / inflammation                                  TNF signaling pathway
#  8:         Adaptive immunity / hematopoiesis                             lymphocyte differentiation
#  9:          Epithelial / gland morphogenesis              glandular epithelial cell differentiation
# 10: Stem cell / development / differentiation               somatic stem cell population maintenance
# 11:                      Cell cycle / mitosis                      negative regulation of cell cycle
# 12:                                Senescence                                    Cellular senescence

# 4.5 Write the full theme table, the per-theme representatives and the focus table.
fwrite(theme_dt, file.path(out_tables, "ORA_theme_assigned.csv"))
fwrite(theme_rep, file.path(out_tables, "ORA_theme_representatives.csv"))
fwrite(focus_dt, file.path(out_tables, "bubble_focus_terms.csv"))


# ============================================================================
# Part 5: Enrichment bubble plot of the focus pathways
# ============================================================================
message("\n========== Part 5: enrichment bubble plot ==========")

# The plotting parameters (font sizes, spacing, colours, bubble sizes, legend,
# save size/dpi) are kept as the established fine-tuned settings. The data fed
# to the plot are the focus representatives selected objectively in Part 4.
bubble_dt <- copy(focus_dt)
bubble_dt[, neglog10_p := -log10(p.adjust)]

# ===== Tunable parameters =====
# ---- Font sizes (pt) ----
axis_x_size <- 4             # x-axis tick label size
axis_y_size <- 4             # y-axis tick label size
axis_title_x_size <- 4.5     # x-axis title size
axis_title_y_size <- 4.5     # y-axis title size (no y title currently; reserved)
legend_title_size <- 4       # legend title size
legend_text_size <- 3.5      # legend label size

# ---- Bubble size (ggplot size, mm) ----
bubble_size_range <- c(1, 3)

# ---- Vertical gap between the plot and the legend (pt) ----
plot_legend_gap <- 0

# ---- Internal spacing of the left p-value legend (pt) ----
p_title_bar_gap <- 2         # gap between the legend title and the colour bar
p_bar_tick_gap <- 2          # gap between the colour bar and the tick labels

# ---- Colour bar width and height (pt) ----
colorbar_len <- 35           # colour bar width
colorbar_thick <- 5          # colour bar height

# ---- Colour bar tick marks ----
colorbar_tick_col <- "white" # tick mark colour
colorbar_tick_lwd <- 0.6     # tick mark line width

# Fraction where the tick is broken: the two halves extend toward the centre and
# leave a one-third gap in the middle.
tick_break_lo <- 0.22
tick_break_hi <- 0.78

# ---- Internal spacing of the right Count legend (pt) ----
count_title_point_gap <- 2.0 # gap between the legend title and the points
count_point_label_gap <- 0.4 # gap between a point and its label
count_label_next_gap <- 0.7  # gap between a label and the next point

# ---- Maximum number of Count keys, arranged in one row ----
max_count_keys <- 6

# ---- Horizontal gap between the two legends (pt) ----
legend_box_gap <- 2.5

# ===== Point rendering constants (replicate geom_point so legend and main plot
# points match in size) =====
.pt <- 72.27 / 25.4          # points per millimetre
.stroke <- 96 / 25.4         # pixel conversion per millimetre
default_stroke <- 0.5        # default geom_point stroke parameter

# Text line heights (pt).
title_line_h <- legend_title_size + 1.5
text_line_h <- legend_text_size + 1.5

# Display-only prettification: replace uppercase underscore names with readable
# labels; the original Description is unchanged.
prettify_desc <- function(x) {
  x[x == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"] <-
    "Hallmark: TNFA Signaling via NFKB"
  x[x == "HALLMARK_MYC_TARGETS_V1"] <-
    "Hallmark: MYC targets V1"
  x[x == "HALLMARK_UV_RESPONSE_DN"] <-
    "Hallmark: UV response DN"
  x
}

# Word-based wrapping: insert a newline once accumulated words exceed width;
# overlong tokens without spaces are hard-cut at width to stay within the label.
wrap_text <- function(x, width) {
  words <- strsplit(x, "\\s+")[[1]]
  hard <- unlist(lapply(words, function(w) {
    if (nchar(w) <= width) w
    else substring(w, seq(1, nchar(w), width),
                   pmin(seq(width, nchar(w) + width, width), nchar(w)))
  }))
  lines <- character(0); cur <- ""
  for (w in hard) {
    if (nchar(cur) == 0) cur <- w
    else if (nchar(cur) + 1 + nchar(w) <= width) cur <- paste(cur, w)
    else { lines <- c(lines, cur); cur <- w }
  }
  paste(c(lines, cur), collapse = "\n")
}
wrap_vec <- function(x, width) {
  vapply(x, wrap_text, character(1), width = width, USE.NAMES = FALSE)
}

# Integer arithmetic sequence for the Count legend keys (integer, evenly spaced,
# 3 to max_n keys, arranged in one row).
select_count_keys <- function(vals, max_n) {
  vals <- sort(unique(vals))
  vmin <- vals[1]; vmax <- vals[length(vals)]
  if (vmin == vmax) return(vmin)
  span <- vmax - vmin
  best <- NULL
  for (n in 3:max_n) {
    d <- max(ceiling(span / (n - 1)), 1)
    last <- vmin + (n - 1) * d
    over <- last - vmax
    if (is.null(best) || over < best$over ||
        (over == best$over && n > best$n))
      best <- list(n = n, d = d, over = over)
  }
  seq(vmin, by = best$d, length.out = best$n)
}

# Map Count (data value) to ggplot size (mm), matching the area (sqrt) mapping
# of scale_size_continuous exactly.
count_to_size <- function(x, cmin, cmax) {
  z <- pmax((x - cmin) / (cmax - cmin), 0)
  bubble_size_range[1] + sqrt(z) * diff(bubble_size_range)
}

# Build a points grob identical to geom_point (controlled via gpar fontsize).
legend_point_grob <- function(gg_size, col = "black") {
  fs <- gg_size * .pt + default_stroke * .stroke / 2
  grid::pointsGrob(0.5, 0.5, pch = 16,
                   gp = grid::gpar(fontsize = fs, col = col))
}

# Left p-value legend (vertical: title / gap / colour bar with ticks / gap /
# tick labels).
build_p_legend <- function(vmin, vmax) {
  p_title <- grid::textGrob(
    expression(-log[10](p.adjust)), x = grid::unit(0, "npc"), just = "left",
    gp = grid::gpar(fontsize = legend_title_size))
  bar_raster <- grid::rasterGrob(
    matrix(colorRampPalette(c("#3B4992", "#EE0000"))(256), nrow = 1),
    width = grid::unit(colorbar_len, "pt"),
    height = grid::unit(colorbar_thick, "pt"))
  tks <- pretty(c(vmin, vmax), n = 3)
  tks <- tks[tks >= vmin & tks <= vmax]
  bar_children <- list(bar_raster)
  tick_labs <- list()
  for (v in tks) {
    xpt <- (v - vmin) / (vmax - vmin) * colorbar_len
    bar_children <- c(bar_children,
      list(grid::linesGrob(
        x = grid::unit(rep(xpt, 2), "pt"),
        y = grid::unit(c(tick_break_hi, 1), "npc"),
        gp = grid::gpar(col = colorbar_tick_col, lwd = colorbar_tick_lwd))),
      list(grid::linesGrob(
        x = grid::unit(rep(xpt, 2), "pt"),
        y = grid::unit(c(0, tick_break_lo), "npc"),
        gp = grid::gpar(col = colorbar_tick_col, lwd = colorbar_tick_lwd))))
    tick_labs[[as.character(v)]] <- grid::textGrob(
      as.character(v), x = grid::unit(xpt, "pt"),
      y = grid::unit(text_line_h / 2, "pt"),
      gp = grid::gpar(fontsize = legend_text_size))
  }
  bar_tree <- grid::gTree(
    children = do.call(grid::gList, bar_children),
    vp = grid::viewport(width = grid::unit(colorbar_len, "pt"),
                        height = grid::unit(colorbar_thick, "pt")))
  tick_tree <- grid::gTree(
    children = do.call(grid::gList, tick_labs),
    vp = grid::viewport(width = grid::unit(colorbar_len, "pt"),
                        height = grid::unit(text_line_h, "pt")))
  g <- gtable::gtable(
    widths = grid::unit(colorbar_len, "pt"),
    heights = grid::unit.c(
      grid::unit(title_line_h, "pt"), grid::unit(p_title_bar_gap, "pt"),
      grid::unit(colorbar_thick, "pt"), grid::unit(p_bar_tick_gap, "pt"),
      grid::unit(text_line_h, "pt")))
  g <- gtable::gtable_add_grob(g, p_title, 1, 1, 1, 1)
  g <- gtable::gtable_add_grob(g, bar_tree, 3, 1, 3, 1)
  g <- gtable::gtable_add_grob(g, tick_tree, 5, 1, 5, 1)
  g
}

# Right Count legend (vertical: title / gap / one row of points and labels).
build_count_legend <- function(count_vals, cmin, cmax) {
  vals <- select_count_keys(count_vals, max_count_keys)
  sizes <- count_to_size(vals, cmin, cmax)
  c_title <- grid::textGrob(
    "Count", x = grid::unit(0, "npc"), just = "left",
    gp = grid::gpar(fontsize = legend_title_size))
  n <- length(vals)
  col_list <- list()
  key_w_pt <- numeric(n)
  for (i in seq_len(n)) {
    fs <- sizes[i] * .pt + default_stroke * .stroke / 2
    key_w_pt[i] <- fs * 0.95
    lab <- grid::textGrob(as.character(vals[i]),
                          gp = grid::gpar(fontsize = legend_text_size))
    col_list <- c(col_list,
      list(grid::unit(key_w_pt[i], "pt")),
      list(grid::unit(count_point_label_gap, "pt")),
      list(grid::grobWidth(lab)))
    if (i < n) col_list <- c(col_list,
      list(grid::unit(count_label_next_gap, "pt")))
  }
  point_row_h <- max(key_w_pt, text_line_h)
  g <- gtable::gtable(
    widths = do.call(grid::unit.c, col_list),
    heights = grid::unit.c(grid::unit(title_line_h, "pt"),
                          grid::unit(count_title_point_gap, "pt"),
                          grid::unit(point_row_h, "pt")))
  g <- gtable::gtable_add_grob(g, c_title, 1, 1, 1, ncol(g))
  ci <- 1
  for (i in seq_len(n)) {
    g <- gtable::gtable_add_grob(g, legend_point_grob(sizes[i]), 3, ci, 3, ci)
    ci <- ci + 1
    ci <- ci + 1  # skip the point-label gap column
    lab <- grid::textGrob(
      as.character(vals[i]), 0.5, 0.5,
      gp = grid::gpar(fontsize = legend_text_size))
    g <- gtable::gtable_add_grob(g, lab, 3, ci, 3, ci); ci <- ci + 1
    if (i < n) ci <- ci + 1  # skip the label-next-point gap column
  }
  g
}

# Combine the two legends (horizontal, top-aligned) in a right-aligned container.
build_legend_all <- function(count_vals, vmin, vmax, cmin, cmax) {
  pg <- build_p_legend(vmin, vmax)
  cg <- build_count_legend(count_vals, cmin, cmax)
  hp <- sum(grid::convertHeight(pg$heights, "pt", valueOnly = TRUE))
  hc <- sum(grid::convertHeight(cg$heights, "pt", valueOnly = TRUE))
  H <- max(hp, hc)
  wp <- sum(grid::convertWidth(pg$widths, "pt", valueOnly = TRUE))
  wc <- sum(grid::convertWidth(cg$widths, "pt", valueOnly = TRUE))
  W <- wp + legend_box_gap + wc
  all <- gtable::gtable(
    widths = grid::unit.c(grid::unit(wp, "pt"),
                          grid::unit(legend_box_gap, "pt"),
                          grid::unit(wc, "pt")),
    heights = grid::unit(H, "pt"))
  all <- gtable::gtable_add_grob(all, pg, 1, 1, 1, 1)
  all <- gtable::gtable_add_grob(all, cg, 1, 3, 1, 3)
  container <- gtable::gtable(
    widths = grid::unit.c(grid::unit(1, "null"), grid::unit(W, "pt")),
    heights = grid::unit(H, "pt"))
  container <- gtable::gtable_add_grob(container, all, 1, 2, 1, 2)
  attr(container, "legend_w") <- W
  attr(container, "legend_h") <- H
  container
}

# Generic bubble plot: take a subset and a file name, order by FoldEnrichment
# and draw. Reading the figure:
#   - x-axis: FoldEnrichment; a point farther right means a stronger enrichment
#     over the background (values > 1 indicate enrichment);
#   - y-axis: the focus pathway labels, ordered from low to high FoldEnrichment;
#   - colour: -log10(p.adjust); a redder point is more significant;
#   - point size: Count, the number of input genes in the term; a larger point
#     means more of the 114 genes fall in that pathway.
# A credible term combines a rightward position, a red colour and a non-trivial
# Count. These are pathway-level associations: they establish biological
# plausibility for the gene set as a whole and do not validate any individual
# TF->TG edge, nor do they compare methods.
make_bubble <- function(dt, fig_name, y_wrap_width, width, height) {
  dt <- copy(dt)
  setorder(dt, FoldEnrichment)
  dt[, ylab := wrap_vec(prettify_desc(Description), y_wrap_width)]
  dt[, ylab := factor(ylab, levels = ylab)]

  p <- ggplot(dt, aes(x = FoldEnrichment, y = ylab)) +
    geom_point(aes(size = Count, color = neglog10_p), shape = 16, alpha = 0.9) +
    scale_color_gradient(low = "#3B4992", high = "#EE0000") +
    scale_size_continuous(range = bubble_size_range) +
    scale_x_continuous(labels = function(x) sprintf("%.1f", x),
                       expand = expansion(mult = c(0.02, 0.08))) +
    labs(x = "FoldEnrichment", y = NULL) +
    theme_bw() +
    theme(
      panel.grid.major.x = element_line(color = "grey90", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(size = axis_x_size, color = "black"),
      axis.text.y = element_text(size = axis_y_size, color = "black"),
      axis.title.x = element_text(size = axis_title_x_size, margin = margin(t = 2)),
      axis.title.y = element_text(size = axis_title_y_size),
      legend.position = "none",
      plot.margin = margin(5, 7, 3, 5)
    )

  g <- ggplotGrob(p)
  cmin <- min(dt$Count); cmax <- max(dt$Count)
  container <- build_legend_all(dt$Count,
                                min(dt$neglog10_p), max(dt$neglog10_p),
                                cmin, cmax)
  lh <- attr(container, "legend_h")
  g <- gtable::gtable_add_rows(
    g, grid::unit.c(grid::unit(plot_legend_gap, "pt"),
                    grid::unit(lh, "pt")), pos = 12)
  g <- gtable::gtable_add_grob(g, container, t = 14, l = 5, b = 14, r = 7)

  ggsave(file.path(out_figures, fig_name), g,
         width = width, height = height,
         dpi = cfg$dpi, limitsize = FALSE)
  invisible(g)
}

# Draw the focus representatives (12 terms in the current run). Height scales
# with the number of rows so labels stay legible.
bubble_height <- 0.1 * nrow(bubble_dt) + 1.0
make_bubble(bubble_dt, "bubble_focus_pathways.png",
            y_wrap_width = 30, width = 1.7, height = bubble_height)


# ============================================================================
# Part 6: Survival analysis in an independent TCGA-LUAD cohort
# ============================================================================
message("\n========== Part 6: TCGA-LUAD survival analysis ==========")

# Purpose: in a large independent cohort with complete clinical follow-up
# (TCGA-LUAD, bulk RNA-seq), test whether expression of the 114 genes is
# associated with overall survival (OS), providing external evidence of clinical
# relevance independent of the single-cell data. This complements the pathway-
# level evidence above and moves the argument to the gene-clinical outcome level.
#
# Statistical rules (fixed before seeing results; no cherry-picking):
#   1) for each gene, split samples objectively into High/Low groups at the
#      cohort-wide expression median;
#   2) the primary test is restricted mean survival time (RMST): set the
#      truncation time tau to the 85th percentile of follow-up and use
#      survRM2::rmst2 to compare the mean survival over [0, tau]. RMST does not
#      rely on the Cox proportional-hazards assumption and has a direct clinical
#      interpretation (mean days gained/lost), and is more robust than a single
#      log-rank p-value;
#   3) proceed only when the RMST p < 0.05, then compute the High/Low RMST ratio
#      for direction (ratio < 1 means the High group has shorter mean survival,
#      i.e. high expression is adverse) and draw a Kaplan-Meier curve; a
#      concordant log-rank p < 0.05 is the objective gate for saving the figure;
#   4) finally, collect the pairs whose TF or TG is a significant gene into
#      predictive_LUAD_regulon, closing the loop from regulatory pairs to
#      clinical outcome.
#
# Data source (UCSC Xena, GDC hub; three files; URLs and manual download steps
# are in the English block below): the STAR TPM expression matrix, the clinical
# table and the survival table, downloaded to
# ./biological_interpretation/survival/ and read/cleaned with data.table.

# Access the GDC TCGA Lung Adenocarcinoma (LUAD) (20 datasets) in UCSC Xena
# (https://xenabrowser.net/datapages/?cohort=GDC%20TCGA%20Lung%20Adenocarcinoma%20(LUAD)&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443).
# 1. Navigate to the "gene expression RNAseq - STAR TPM (n=589)" section in GDC Hub 
# (https://xenabrowser.net/datapages/?dataset=TCGA-LUAD.star_tpm.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443)
# and download the TPM expression matrix 
# (https://gdc.xenahubs.net/download/TCGA-LUAD.star_tpm.tsv.gz).
# 2. Navigate to the "phenotype - Phenotype (n=721)" section in GDC Hub 
# (https://xenabrowser.net/datapages/?dataset=TCGA-LUAD.clinical.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443)
# and download the clinical information for each sample 
# (https://gdc.xenahubs.net/download/TCGA-LUAD.clinical.tsv.gz).
# 3. Navigate to the "phenotype - survival data (n=645)" section in GDC Hub 
# (https://xenabrowser.net/datapages/?dataset=TCGA-LUAD.survival.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443)
# and download the survival information for each sample 
# (https://gdc.xenahubs.net/download/TCGA-LUAD.survival.tsv.gz).
# Download all files to I:\scDARI_Paper\5-apply\biological_interpretation\survival and extract them to this folder for viewing in Excel.

# Network downloads may fail in restricted environments; the whole module is
# wrapped in tryCatch, so on failure it prints an English message and skips
# gracefully without affecting any earlier results.

# 6.1 Directories and file inventory (showWarnings = TRUE).
sur_root        <- file.path(out_root, "survival")        # raw data and survival result tables
out_sur_figures <- file.path(out_figures, "survival")    # survival curves (PNG, 300 dpi)
dir.create(sur_root, recursive = TRUE, showWarnings = TRUE)
dir.create(out_sur_figures, recursive = TRUE, showWarnings = TRUE)

# Download URLs of the three UCSC Xena files (the vector names are the saved file
# names, convenient for looped download and decompression).
xena_urls <- c(
  "TCGA-LUAD.star_tpm.tsv.gz" = "https://gdc.xenahubs.net/download/TCGA-LUAD.star_tpm.tsv.gz",
  "TCGA-LUAD.clinical.tsv.gz" = "https://gdc.xenahubs.net/download/TCGA-LUAD.clinical.tsv.gz",
  "TCGA-LUAD.survival.tsv.gz" = "https://gdc.xenahubs.net/download/TCGA-LUAD.survival.tsv.gz"
)

# 6.2 Download, decompression, reading and cleaning are all inside the fault-
#     tolerant block: any network/decompression/read failure is caught by
#     run_safe and the whole survival module skips gracefully, never affecting
#     the analyses already completed.
survival_ok <- FALSE
r <- run_safe("TCGA-LUAD download and wrangling", {
  # The large file (the STAR TPM archive is about 168 MB) would be interrupted
  # at the default timeout of 60 s; raise the download timeout to one hour and
  # restore it on exit so other settings are unaffected.
  old_timeout <- getOption("timeout"); options(timeout = 3600)
  on.exit(options(timeout = old_timeout), add = TRUE)

  # ---- Download (only when the local gz is missing); mode="wb" is binary so
  # line endings are not rewritten ----
  for (f in names(xena_urls)) {
    gz <- file.path(sur_root, f)
    if (!file.exists(gz)) {
      message("Downloading: ", xena_urls[[f]])
      download.file(xena_urls[[f]], gz, mode = "wb")
    }
  }

  # Robust decompression: prefer the system gzip -dk (keeps the gz); if gzip is
  # absent or the command fails, fall back to R's built-in gzcon streaming so a
  # tsv is produced on every platform.
  gunzip_safe <- function(gz, tsv) {
    if (file.exists(tsv)) return(invisible(TRUE))
    has_gzip <- nzchar(Sys.which("gzip"))
    if (has_gzip) {
      status <- tryCatch(
        system2("gzip", c("-dk", shQuote(gz))),
        error = function(e) -1)
      if (!is.null(status) && !identical(status, 0L) && !file.exists(tsv))
        message("System gzip failed; falling back to R decompression")
    }
    if (!file.exists(tsv)) {
      in_con  <- gzfile(gz, "rb")
      out_con <- file(tsv, "wb")
      on.exit(close(in_con), add = TRUE); on.exit(close(out_con), add = TRUE)
      while (length(chunk <- readBin(in_con, what = "raw", n = 1e6)) > 0)
        writeBin(chunk, out_con)
    }
    invisible(TRUE)
  }

  # ---- Decompress, only when the tsv is missing ----
  for (f in names(xena_urls)) {
    gz  <- file.path(sur_root, f)
    tsv <- sub("\\.gz$", "", gz)
    gunzip_safe(gz, tsv)
  }

  # ---- Read: STAR TPM expression, survival outcome and the clinical table ----
  tpm <- fread(file.path(sur_root, "TCGA-LUAD.star_tpm.tsv"))
  # The variable name avoids clashing with the survival package; the survival
  # table has four columns: sample, OS.time, OS and _PATIENT.
  survival_dt <- fread(file.path(sur_root, "TCGA-LUAD.survival.tsv"))
  stopifnot(all(c("sample", "OS.time", "OS", "_PATIENT") %in% names(survival_dt)))
  # Patient-independence safeguard: if a patient has several records, keep the
  # first per patient and report it, avoiding duplicate weighting; normally there
  # are no duplicates and this step changes nothing.
  dup_n <- sum(duplicated(survival_dt$`_PATIENT`))
  if (dup_n > 0) {
    message("Note: ", dup_n, " duplicated patients; keeping the first record per patient")
    survival_dt <- survival_dt[!duplicated(`_PATIENT`)]
  }
  # The current RMST workflow does not use the clinical table directly; it is
  # read only for complete documentation and for later multivariable analysis.
  clinical <- fread(file.path(sur_root, "TCGA-LUAD.clinical.tsv"))

  # ---- Strip the Ensembl version suffix, then map to SYMBOL/ENTREZID with 
  # bitr ----
  setnames(tpm, 1, "Ensembl_ID")
  tpm[, Ensembl_ID := sub("\\..*$", "", Ensembl_ID)]
  gene_symbol <- bitr(tpm$Ensembl_ID, fromType = "ENSEMBL",
                      toType = c("SYMBOL", "ENTREZID"), OrgDb = org.Hs.eg.db)
  setDT(gene_symbol)
  tpm <- merge(tpm, gene_symbol, by.x = "Ensembl_ID", by.y = "ENSEMBL",
               all.x = TRUE)
  # Fix the annotation columns to the first three.
  setcolorder(tpm, c("Ensembl_ID", "SYMBOL", "ENTREZID"))
  tpm <- na.omit(tpm, cols = "SYMBOL")
  raw_sample_cols <- setdiff(names(tpm), c("Ensembl_ID", "SYMBOL", "ENTREZID"))
  # Remove all-zero expression rows.
  tpm <- tpm[rowSums(tpm[, ..raw_sample_cols]) > 0]
  # Aggregate by SYMBOL using the mean (merge when one symbol maps to several
  # Ensembl IDs); the result has SYMBOL plus sample columns and no longer
  # contains Ensembl_ID or ENTREZID.
  tpm <- tpm[, lapply(.SD, mean), by = SYMBOL, .SDcols = raw_sample_cols]
  # Keep only the genes among the 114 that are actually matched.
  tpm <- tpm[SYMBOL %in% gene_symbols]
  # Determine the sample columns explicitly by name (not by position), ensuring
  # all samples are used and avoiding accidental deletion by positional index.
  sample_cols <- setdiff(names(tpm), "SYMBOL")
  stopifnot(length(sample_cols) > 0)

  # ---- The TF/TG genes of the current set actually available in the bulk cohort
  TFs <- intersect(tf_vec, tpm$SYMBOL)
  TGs <- intersect(tg_vec, tpm$SYMBOL)
  list(tpm = tpm, survival_dt = survival_dt, sample_cols = sample_cols,
       TFs = TFs, TGs = TGs)
})
# Note: 138 duplicated patients; keeping the first record per patient
# 'select()' returned 1:many mapping between keys and columns
# [TCGA-LUAD download and wrangling] elapsed 35.78 secs
# Warning message:
# In bitr(tpm$Ensembl_ID, fromType = "ENSEMBL", toType = c("SYMBOL",  :
#   40.1% of input gene IDs are fail to map...

if (r$ok) {
  tpm         <- r$value$tpm
  survival_dt <- r$value$survival_dt
  sample_cols <- r$value$sample_cols
  TFs         <- r$value$TFs
  TGs         <- r$value$TGs
  survival_ok <- TRUE
  message("Bulk TPM source columns: ", length(sample_cols),
          " | TFs available: ", length(TFs), " | TGs available: ", length(TGs))
}
# Bulk TPM source columns: 589 | TFs available: 71 | TGs available: 41

# 6.3 Per-gene RMST survival statistics and Kaplan-Meier visualisation (rules
# fixed in advance; a serial for loop).
if (survival_ok) {
  survival_info <- list()

  # Put figures in two sub-directories by TF/TG.
  for (d in file.path(out_sur_figures, c("TF", "TG"))) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = TRUE)
  }; rm(d)

  # Significance threshold, gene types and the switches that allow plotting.
  p_value_threshold <- 0.05
  gene_type_set <- c("TF", "TG")
  draw <- c(TRUE, TRUE)
  names(draw) <- gene_type_set

  # Collector: record the raw p of every gene that completes RMST (including non-
  # significant ones) for a single BH correction after the loop.
  rmst_p_collect <- list()

  t1 <- Sys.time()
  for (gene_type in gene_type_set) {
    survival_info[[gene_type]] <- list()
    if (gene_type == "TF") { genes <- TFs } else { genes <- TGs }
    # One result row per gene: RMST ratio, RMST p, direction, log-rank p and
    # whether a plot is produced.
    survival_info[[gene_type]][["result"]] <- data.frame(matrix(
      NA, nrow = length(genes), ncol = 5,
      dimnames = list(genes, c("rmst_area_ratio_of_group_high_to_low",
                               "p_of_rmst_area_ratio_of_group_high_to_low",
                               "features", "surv_pvalue", "plot"))
    ))
    n_gene <- length(genes)
    t2 <- Sys.time()

    for (current_gene in genes) {
      survival_info[[gene_type]][[current_gene]] <- list()
      survival_info[[gene_type]][[current_gene]][[gene_type]] <- current_gene

      # Extract the gene's expression across all samples (indexed by column name,
      # covering every sample).
      gene_expression <- as.numeric(tpm[SYMBOL == current_gene, ..sample_cols])
      survival_info[[gene_type]][[current_gene]][["gene_expression"]] <- gene_expression
      sample_ids <- sample_cols
      survival_info[[gene_type]][[current_gene]][["sample_ids"]] <- sample_ids

      expr_df <- data.frame(sample = sample_ids, expression = gene_expression)
      surv_data <- merge(survival_dt, expr_df, by = "sample")
      # Patient-level duplicates were removed when the clinical table was built
      # (138 duplicates, first record kept), and this merge restricts each gene
      # to the matched, deduplicated cohort: 479 patients (239 High, 240 Low).
      # The 589 TPM columns are the source count, not the analyzed sample size.
      
      # Objective grouping at the expression median (strictly above the median is
      # High, otherwise Low); the rule does not look at the outcome.
      surv_data$group <- ifelse(
        surv_data$expression > median(surv_data$expression, na.rm = TRUE),
        "High", "Low")
      survival_info[[gene_type]][[current_gene]][["survival_data"]] <- surv_data

      # RMST truncation time tau: the 85th percentile of follow-up.
      tau <- quantile(surv_data$OS.time, 0.85, na.rm = TRUE)
      survival_info[[gene_type]][[current_gene]][["stage_time_tau_for_RMST_calculation"]] <- tau

      rmst_result <- tryCatch({
        survRM2::rmst2(
          time = surv_data$OS.time,
          status = surv_data$OS,
          arm = ifelse(surv_data$group == "High", 1, 0),
          tau = tau,
          alpha = p_value_threshold
        )
      }, error = function(e) NULL)
      if (is.null(rmst_result)) {
        survival_info[[gene_type]][[current_gene]] <- NULL
        next
      }
      survival_info[[gene_type]][[current_gene]][["RMST_result"]] <- rmst_result

      # The largest p in the unadjusted RMST result is the gene's RMST p-value.
      p_max <- max(rmst_result$unadjusted.result[, "p"])
      subsequent_analysis <- p_max < p_value_threshold
      # Record the raw RMST p regardless of significance for the later cross-gene
      # BH correction.
      rmst_p_collect[[length(rmst_p_collect) + 1]] <-
        data.table(gene = current_gene, gene_type = gene_type, rmst_p = p_max)

      time_period <- format(Sys.time() - t2)
      time_period_spilt <- strsplit(time_period, " ")[[1]]
      position <- match(current_gene, genes)
      message(gene_type, " - ", current_gene, " - ", position, "/", n_gene,
              " - ", time_period, " - Expected ",
              round(as.numeric(time_period_spilt[1]) / position *
                    (n_gene - position), digits = 3), " ",
              time_period_spilt[2], " remaining")
      survival_info[[gene_type]][[current_gene]][["subsequent_analysis"]] <- subsequent_analysis

      if (subsequent_analysis) {
        # Ratio of the RMST estimates of the High and Low groups.
        rmst_high <- rmst_result$RMST.arm1$rmst["Est."]
        rmst_low  <- rmst_result$RMST.arm0$rmst["Est."]
        rmst_ratio <- rmst_high / rmst_low

        survival_info[[gene_type]][[current_gene]][["rmst_area_ratio_of_group_high_to_low"]] <- rmst_ratio
        survival_info[[gene_type]][["result"]][current_gene, "rmst_area_ratio_of_group_high_to_low"] <- rmst_ratio
        survival_info[[gene_type]][[current_gene]][["p_of_rmst_area_ratio_of_group_high_to_low"]] <- p_max
        survival_info[[gene_type]][["result"]][current_gene, "p_of_rmst_area_ratio_of_group_high_to_low"] <- p_max

        # Direction: ratio < 1 means the High group has shorter mean survival
        # (high expression is adverse) and the plot is drawn; otherwise low
        # expression is adverse and no plot is drawn.
        if (rmst_ratio < 1) {
          survival_info[[gene_type]][["result"]][current_gene, "features"] <- "high"
          draw_sur <- TRUE
        } else {
          survival_info[[gene_type]][["result"]][current_gene, "features"] <- "low"
          draw_sur <- FALSE
        }

        fit <- survfit(Surv(OS.time, OS) ~ group, data = surv_data)
        survival_info[[gene_type]][[current_gene]][["survival_fit"]] <- fit

        if (draw[gene_type] & draw_sur) {
          # Main plot theme: control the axis line width, tick width and the
          # bottom margin of the main plot.
          my_plot_theme <- theme_survminer() +
            theme(
              axis.line   = element_line(colour = "black", linewidth = 0.15),
              axis.ticks  = element_line(colour = "black", linewidth = 0.15),
              plot.margin = margin(t = 0, r = 0, b = 2, l = 0),
              legend.margin = margin(t = 0, r = 12, b = -4, l = 0),
              legend.box.spacing = unit(0, "points"),
              legend.key.width = unit(0.6, "lines"), # The legend key width.
              # The horizontal legend spacing; 
              # tighten the key-label and label-next-key gaps.
              legend.spacing.x = unit(0, "points")
            )

          # Risk-table theme: control the risk-table title, axes, labels and the
          # top margin.
          my_table_theme <- theme(
            plot.title   = element_text(size = 4.5, face = "plain", colour = "black",
                                        margin = margin(t = 0, r = 0, b = 1.5, l = 0)),
            axis.title.x = element_text(size = 4, face = "plain", colour = "black"),
            axis.title.y = element_text(size = 4, face = "plain", colour = "black"),
            axis.text.x  = element_text(size = 4, face = "plain", colour = "black"),
            # The right margin of the y-axis group labels (High/Low) defaults to
            # 2.4 pt; reduce to 0.6 pt (one quarter), shrinking the gap between
            # the labels and the number table.
            axis.text.y  = element_text(size = 4, face = "plain", colour = "black",
                                        margin = margin(t = 0, r = 0, b = 0, l = 0)),
            axis.line    = element_line(colour = "black", linewidth = 0.15),
            axis.ticks   = element_line(colour = "black", linewidth = 0.15),
            panel.background = element_blank(),
            plot.margin = margin(t = 0, r = 0, b = 0, l = 0)
          )

          survival_curve_plot = ggsurvplot(
            fit, data = surv_data,
            pval = TRUE,
            pval.size = 1.5,                            # p-value font size
            pval.coord = c(max(fit$time) * 0.02, 0.15),  # p-value position (data coordinates x, y)
            risk.table = TRUE,
            risk.table.fontsize = 1.5,                    # risk-table number label size
            ggtheme = my_plot_theme,                    # main plot theme: axis/tick line widths, bottom margin
            tables.theme = my_table_theme,              # risk-table title, axis titles, axis labels
            tables.height = 0.28,
            size = 0.4,                                 # survival curve line width (geom_step linewidth)
            censor.size = 1.5,                          # censoring mark (plus) size; default 4.5
            palette = c("red", "blue"),
            legend.title = current_gene,
            xlab = "Time (Days)",
            font.legend   = c(4, "plain", "black"),   # legend text and title
            font.x        = c(4.5, "plain", "black"),   # x-axis title
            font.y        = c(4.5, "plain", "black"),   # y-axis title
            font.tickslab = c(4, "plain", "black")    # axis tick labels
          )

          # After all internal ggsurvplot processing, overlay a theme on the main
          # plot last to force the axis titles to black at 4.5 pt. Running last
          # gives it the highest priority, unaffected by survminer's internal
          # font.x mechanism or the global theme.
          survival_curve_plot$plot <- survival_curve_plot$plot +
            theme(
              axis.title.x = element_text(size = 4.5, face = "plain", colour = "black"),
              axis.title.y = element_text(size = 4.5, face = "plain", colour = "black")
            )

          survival_info[[gene_type]][[current_gene]][["survival_curve_plot"]] <- survival_curve_plot

          # Extract the log-rank p shown on the figure, from the same source as
          # ggsurvplot's pval = TRUE.
          current_surv_p <- surv_pvalue(fit, data = surv_data)$pval
          survival_info[[gene_type]][["result"]][current_gene, "surv_pvalue"] <- current_surv_p
          # Save the figure and set the plot column to TRUE only when this p is
          # below the threshold (0.05); otherwise do not save it.
          if (!is.na(current_surv_p) && current_surv_p < p_value_threshold) {
            survival_info[[gene_type]][["result"]][current_gene, "plot"] <- TRUE
            ggsave(file.path(out_sur_figures, gene_type,
                             paste0(current_gene, "_survival_curve_plot.png")),
                   plot = survminer::arrange_ggsurvplots(
                     list(survival_curve_plot), print = TRUE, ncol = 1, nrow = 1),
                   width = 1.9, height = 1.9, dpi = 300)
          }
        }
      }
    }
  }
  t2 <- Sys.time(); print(t2 - t1)
  local({
    ref_sd <- survival_info[["TF"]][[
      setdiff(names(survival_info[["TF"]]), "result")[1]
    ]][["survival_data"]]
    message("Analyzed patients per gene: ", nrow(ref_sd),
            " (High ", sum(ref_sd$group == "High"),
            ", Low ", sum(ref_sd$group == "Low"), ")")
  })
  # Analyzed patients per gene: 479 (High 239, Low 240)
  
  # Save the complete survival information.
  saveRDS(survival_info, file.path(sur_root, "survival_info.rds"))

  # 6.4 Cross-gene multiple-testing correction:
  # Apply a single Benjamini-Hochberg correction to the raw RMST p-values of all
  # tested genes and report transparently how many are significant at the raw
  # level and after BH. This step only adds q-values to assess robustness.
  mt_dt <- rbindlist(rmst_p_collect)
  mt_dt[, rmst_p_BH := p.adjust(rmst_p, method = "BH")]
  # Add back the direction and log-rank p from the result table (only significant
  # genes have values).
  mt_dt[, `:=`(direction = NA_character_, logrank_p = NA_real_)]
  for (gt in gene_type_set) {
    rt <- survival_info[[gt]][["result"]]
    for (g in rownames(rt)) {
      mt_dt[gene == g & gene_type == gt, `:=`(
        direction = rt[g, "features"], logrank_p = rt[g, "surv_pvalue"])]
    }
  }
  mt_dt[, `:=`(sig_raw = rmst_p < p_value_threshold,
               sig_BH  = rmst_p_BH < p_value_threshold)]
  setorder(mt_dt, gene_type, rmst_p)
  fwrite(mt_dt, file.path(sur_root, "survival_multiple_testing.csv"))
  message("RMST raw p<0.05: ", mt_dt[, sum(sig_raw)], " of ", nrow(mt_dt),
          " tested genes | after BH correction: ", mt_dt[, sum(sig_BH)])
  # Result tiers:
  #   - core conclusion: genes still significant after BH (sig_BH = TRUE), the
  #     most robust evidence;
  #   - exploratory: genes with only raw p < 0.05 that fail BH, termed nominally
  #     associated.
  # The generated KM figures cover both tiers, so the BH status of each figure is
  # found directly by gene in survival_multiple_testing.csv, keeping figures,
  # tables and the main text consistent.

  # Keep genes with a complete result row (non-NA in every column), which means
  # they pass both the RMST threshold and a log-rank test. This reduces the 19
  # raw RMST-significant genes to 13 complete-case genes (7 TF, 6 TG). The six
  # raw-significant genes removed here (CEBPB, XRCC5, HDGF, CD74, TOP1,
  # LRRC59; obtainable with setdiff) do not meet the log-rank cutoff: five have
  # a log-rank p >= 0.05, while CD74 has direction "low" and no log-rank p.
  # Hence 18 of the 19 raw-significant genes carry a log-rank value by design,
  # and the 13 complete genes are exactly those with log-rank p < 0.05. They
  # map to the 30 pairs of the regulon built below.
  TFs_sur <- rownames(na.omit(survival_info[["TF"]][["result"]]))
  TGs_sur <- rownames(na.omit(survival_info[["TG"]][["result"]]))
  local({
    res_tf <- survival_info[["TF"]][["result"]]
    res_tg <- survival_info[["TG"]][["result"]]
    # Exact script lines 1566-1567.
    TFs_sur <- rownames(na.omit(res_tf))
    TGs_sur <- rownames(na.omit(res_tg))
    raw <- mt_dt[sig_raw == TRUE]
    complete <- c(TFs_sur, TGs_sur)
    dropped <- setdiff(raw$gene, complete)
    reg <- metrics_df[metrics_df$TF %in% TFs_sur | metrics_df$TG %in% TGs_sur, ]
    lr_sig <- raw[!is.na(logrank_p) & logrank_p < 0.05, gene]
    fmt <- function(x) paste(names(x), x, sep = "=", collapse = ", ")
    
    message("ncol(result) = ", ncol(res_tf), " columns must all be non-NA")
    message("19 raw RMST-significant: nrow = ", nrow(raw),
            " | table(gene_type): ", fmt(table(raw$gene_type)))
    message("7 complete TF: length(TFs_sur) = ", length(TFs_sur))
    message("6 complete TG: length(TGs_sur) = ", length(TGs_sur))
    message("13 complete total: length = ", length(complete))
    message("6 dropped: length(setdiff) = ", length(dropped),
            " | genes: ", paste(dropped, collapse = ","))
    message("18 raw genes with a log-rank value: ", sum(!is.na(raw$logrank_p)),
            " | table(is.na): ", fmt(table(is.na(raw$logrank_p))))
    message("30 regulon pairs: nrow = ", nrow(reg))
    message("setequal(complete, logrank<0.05): ",
            setequal(sort(complete), sort(lr_sig)))
  })
  # ncol(result) = 5 columns must all be non-NA
  # 19 raw RMST-significant: nrow = 19 | table(gene_type): TF=12, TG=7
  # 7 complete TF: length(TFs_sur) = 7
  # 6 complete TG: length(TGs_sur) = 6
  # 13 complete total: length = 13
  # 6 dropped: length(setdiff) = 6 | genes: CEBPB,XRCC5,HDGF,CD74,TOP1,LRRC59
  # 18 raw genes with a log-rank value: 18 | table(is.na): FALSE=18, TRUE=1
  # 30 regulon pairs: nrow = 30
  # setequal(complete, logrank<0.05): TRUE
  
  # Pairs hitting a significant TF or a significant TG form the clinical
  # predictive regulon.
  predictive_LUAD_regulon <- as.data.frame(
    metrics_df[metrics_df$TF %in% TFs_sur | metrics_df$TG %in% TGs_sur, ])
  # Add survival statistic columns with TF_/TG_ prefixes, initialised to NA.
  predictive_LUAD_regulon[, c(
    paste0("TF_", colnames(survival_info[["TF"]][["result"]])),
    paste0("TG_", colnames(survival_info[["TG"]][["result"]]))
  )] <- NA
  for (col in colnames(survival_info[["TF"]][["result"]])) {
    for (tf in TFs_sur) {
      predictive_LUAD_regulon[predictive_LUAD_regulon$TF == tf,
                              paste0("TF_", col)] <-
        survival_info[["TF"]][["result"]][tf, col]
    }
    for (tg in TGs_sur) {
      predictive_LUAD_regulon[predictive_LUAD_regulon$TG == tg,
                              paste0("TG_", col)] <-
        survival_info[["TG"]][["result"]][tg, col]
    }
  }
  
  # ===== 6.5 Merge the cross-gene multiple-testing information (mt_dt) into the regulon =====
  mt_tf <- mt_dt[gene_type == "TF"]
  mt_tg <- mt_dt[gene_type == "TG"]
  i_tf <- match(predictive_LUAD_regulon$TF, mt_tf$gene)
  i_tg <- match(predictive_LUAD_regulon$TG, mt_tg$gene)
  predictive_LUAD_regulon$TF_rmst_p_BH <- mt_tf$rmst_p_BH[i_tf]
  predictive_LUAD_regulon$TF_sig_raw   <- mt_tf$sig_raw[i_tf]
  predictive_LUAD_regulon$TF_sig_BH    <- mt_tf$sig_BH[i_tf]
  predictive_LUAD_regulon$TG_rmst_p_BH <- mt_tg$rmst_p_BH[i_tg]
  predictive_LUAD_regulon$TG_sig_raw   <- mt_tg$sig_raw[i_tg]
  predictive_LUAD_regulon$TG_sig_BH    <- mt_tg$sig_BH[i_tg]

  saveRDS(predictive_LUAD_regulon,
          file.path(sur_root, "predictive_LUAD_regulon.rds"))
  # Also write a CSV.
  fwrite(as.data.table(predictive_LUAD_regulon),
         file.path(sur_root, "predictive_LUAD_regulon.csv"))
  message("Predictive regulon pairs: ", nrow(predictive_LUAD_regulon))
} else {
  message("Survival module skipped: TCGA data unavailable in this environment. ",
          "Re-run with network access (or place the three Xena files in ",
          normalizePath(file.path(out_root, "survival"), mustWork = FALSE),
          ") to enable it.")
}
# TF - BANF1 - 4/71 - 0.05741191 secs - Expected 0.962 secs remaining
# TF - YAP1 - 22/71 - 3.475084 secs - Expected 7.74 secs remaining
# TF - SUPT16H - 27/71 - 5.70152 secs - Expected 9.291 secs remaining
# TF - ERF - 30/71 - 8.052731 secs - Expected 11.005 secs remaining
# TF - HNRNPL - 50/71 - 11.32132 secs - Expected 4.755 secs remaining
# TF - KLF4 - 59/71 - 14.23749 secs - Expected 2.896 secs remaining
# TF - PPP2R1A - 66/71 - 17.82436 secs - Expected 1.35 secs remaining
# TG - BAZ1B - 2/41 - 0.02147007 secs - Expected 0.419 secs remaining
# TG - LRP10 - 11/41 - 4.092685 secs - Expected 11.162 secs remaining
# TG - CALM3 - 21/41 - 7.687453 secs - Expected 7.321 secs remaining
# TG - ALKBH5 - 28/41 - 11.84144 secs - Expected 5.498 secs remaining
# TG - STK26 - 33/41 - 15.99351 secs - Expected 3.877 secs remaining
# TG - TSC22D2 - 38/41 - 21.21263 secs - Expected 1.675 secs remaining
# Time difference of 57.1732 secs
# Analyzed patients per gene: 479 (High 239, Low 240)
# RMST raw p<0.05: 19 of 112 tested genes | after BH correction: 4
# ncol(result) = 5 columns must all be non-NA
# 19 raw RMST-significant: nrow = 19 | table(gene_type): TF=12, TG=7
# 7 complete TF: length(TFs_sur) = 7
# 6 complete TG: length(TGs_sur) = 6
# 13 complete total: length = 13
# 6 dropped: length(setdiff) = 6 | genes: CEBPB,XRCC5,HDGF,CD74,TOP1,LRRC59
# 18 raw genes with a log-rank value: 18 | table(is.na): FALSE=18, TRUE=1
# 30 regulon pairs: nrow = 30
# setequal(complete, logrank<0.05): TRUE
# Predictive regulon pairs: 30

# ======================================================================
# Column guide for predictive_LUAD_regulon (36 columns, three groups)
# Interpretation rule: this table holds univariable single-gene expression-OS
# associations, so they can only be called survival-associated, not independent
# prognostic or predictive; the latter would require multivariable Cox adjustment.
# ----------------------------------------------------------------------
# Group A: dynamics QC metrics from metrics_df (20 columns, fixed in Script 2,
# not recomputed here)
#   pair               unique pair identifier (usually the concatenated TF and TG); ID only.
#   TF / TG            the transcription factor / target gene symbols of the pair; IDs only.
#   continuous_status  continuous dynamics fate. converged = smooth trajectories
#                      settle at an equilibrium and is the ideal case; to_boundary
#                      = the start lies outside the basin of attraction, slow =
#                      convergence too slow, extreme = the equilibrium is outside
#                      the interpretable range, progressively worse. All 94 pairs
#                      here are converged, so the column has no discrimination in
#                      this result but objectively shows every retained pair meets
#                      the strictest convergence condition.
#   equilibrium_type   equilibrium type. stable focus = stable focus (complex
#                      conjugate eigenvalues, oscillatory convergence); stable
#                      node = stable node (real eigenvalues, monotone convergence).
#                      Both are stable equilibria and the QC keeps only stable
#                      types, with no ranking between them; all 94 pairs here are
#                      stable focus.
#   x_ast / y_ast      equilibrium coordinates on the TF / TG axes (in-model
#                      units); used with the phase plot to judge whether they lie
#                      in a plausible expression range, and not scored alone.
#   Delta              Jacobian discriminant tr^2 - 4det. Delta < 0 gives a stable
#                      focus and >= 0 a stable node; used only to classify the equilibrium.
#   rmse_tfe / rmse_tge  root mean squared error of the TFE (TF expression) / TGE
#                      (TG expression) fit; smaller is better.
#   nrmse_tfe / nrmse_tge  normalised RMSE (RMSE divided by the observed mean),
#                      removing units so pairs can be compared; smaller is better.
#   cor_tfe / cor_tge  Spearman correlation between the fitted and observed
#                      values; larger is better, and the QC hard requirement is > 0.
#   nrmse_tfe_r / nrmse_tge_r  percentile rank of the corresponding nrmse across
#                      all candidate pairs (rank(-nrmse)/n, so smaller error ranks
#                      higher); values in (0,1], closer to 1 is better.
#   cor_tfe_r / cor_tge_r  percentile rank of the corresponding cor (rank(cor)/n,
#                      so higher correlation ranks higher); values in (0,1], closer
#                      to 1 is better.
#   pGRN_IS            importance score from the upstream static pGRN (scDARI); larger is better.
#   IS                 integrated importance = the mean of the four fit percentile
#                      ranks and pGRN_IS; larger is better and is the single basis
#                      for ranking and truncation in Script 2.
# ----------------------------------------------------------------------
# Group B: survival statistics (the result table; 5 columns each for TF_/TG_,
# 10 columns in total)
#   {TF,TG}_rmst_area_ratio_of_group_high_to_low
#                      RMST (restricted mean survival time) ratio of the High to
#                      the Low group; the effect size. < 1 = the High group has a
#                      shorter RMST and high expression is adverse (features =
#                      high); > 1 = high expression is favourable (features = low).
#                      Farther from 1 is a stronger effect, and good/bad must be
#                      read together with the direction.
#   {TF,TG}_p_of_rmst_area_ratio_of_group_high_to_low
#                      raw p-value of the RMST comparison (the largest p across
#                      contrasts, the most conservative choice); smaller is
#                      better, and < 0.05 is raw significance.
#   {TF,TG}_features   direction label. high = the High group has a worse outcome
#                      (ratio < 1); low = the High group has a better outcome
#                      (ratio > 1). It describes direction only and is not a value
#                      judgement; the large majority in this batch are high.
#   {TF,TG}_surv_pvalue  log-rank test p-value; smaller is better and < 0.05
#                      corroborates the RMST result.
#   {TF,TG}_plot       logical flag for whether the plotting condition (both RMST
#                      and log-rank significant) is met. TRUE = a corresponding
#                      KM curve exists and the evidence is presented more fully;
#                      FALSE/NA = no plot.
# ----------------------------------------------------------------------
# Group C: multiple-testing correction information from mt_dt (3 columns each
# for TF_/TG_, 6 columns in total)
#   {TF,TG}_rmst_p_BH  q-value after a single BH correction of the gene's RMST p
#                      across all tested genes; smaller is better. < 0.05 means it
#                      stays significant after multiple-testing correction and is
#                      the highest-grade evidence.
#   {TF,TG}_sig_raw    whether the raw p is < 0.05. TRUE = nominally significant,
#                      FALSE = not significant.
#   {TF,TG}_sig_BH     whether the BH q is < 0.05. TRUE = robustly significant
#                      (the core conclusion and the main-text focus); FALSE = fails
#                      correction, so even when sig_raw is TRUE it is exploratory.
# ----------------------------------------------------------------------
# Whole-row judgement (ordered by evidence strength)
#   Best: at least one of the TF or TG has sig_BH = TRUE with a clear direction,
#         and that endpoint ranks high on the Group A fit quality (high IS); it
#         can serve as core regulon evidence.
#   Next: both endpoints are only sig_raw = TRUE and sig_BH = FALSE; this is
#         exploratory and should be worded as nominally associated, not placed
#         alongside the core conclusion.
#   Note: this table only includes pairs with at least one raw-significant
#         endpoint, so there is no row where both sig_raw are FALSE; a gene
#         without a plot (plot not TRUE) is not ineffective, it merely did not
#         meet both significance conditions at once.
# ======================================================================

# ----------------------------------------------------------------------
# Interactive diagnostic checks on predictive_LUAD_regulon:
# (i) its 36-column structure, 
# (ii) that the dynamics QC is homogeneous across the retained pairs, 
# and (iii) how the survival signal separates into BH-robust (core) and nominal 
# (exploratory) evidence.
# ----------------------------------------------------------------------

# List the 36 columns. They fall into three groups: dynamics QC inherited from
# metrics_df (columns 1-20), per-gene survival statistics with TF_/TG_ prefixes
# (21-30), and cross-gene BH correction flags (31-36).
colnames(predictive_LUAD_regulon)
#  [1] "pair"                                         "TF"                                           "TG"                                          
#  [4] "continuous_status"                            "equilibrium_type"                             "x_ast"                                       
#  [7] "y_ast"                                        "Delta"                                        "rmse_tfe"                                    
# [10] "rmse_tge"                                     "nrmse_tfe"                                    "nrmse_tge"                                   
# [13] "cor_tfe"                                      "cor_tge"                                      "nrmse_tfe_r"                                 
# [16] "nrmse_tge_r"                                  "cor_tfe_r"                                    "cor_tge_r"                                   
# [19] "pGRN_IS"                                      "IS"                                           "TF_rmst_area_ratio_of_group_high_to_low"     
# [22] "TF_p_of_rmst_area_ratio_of_group_high_to_low" "TF_features"                                  "TF_surv_pvalue"                              
# [25] "TF_plot"                                      "TG_rmst_area_ratio_of_group_high_to_low"      "TG_p_of_rmst_area_ratio_of_group_high_to_low"
# [28] "TG_features"                                  "TG_surv_pvalue"                               "TG_plot"                                     
# [31] "TF_rmst_p_BH"                                 "TF_sig_raw"                                   "TF_sig_BH"                                   
# [34] "TG_rmst_p_BH"                                 "TG_sig_raw"                                   "TG_sig_BH"

# Every retained pair is "converged": smooth trajectories settle at an
# equilibrium, so the strictest convergence condition holds for all 30 rows.
table(predictive_LUAD_regulon$continuous_status)
# converged 
#        30

# Every equilibrium is a "stable focus" (complex conjugate eigenvalues,
# oscillatory convergence). All retained pairs are stable; this column has no
# discrimination here but confirms no unstable pair entered the regulon.
table(predictive_LUAD_regulon$equilibrium_type)
# stable focus 
#           30 

# Frequency of equilibria after rounding coordinates to two decimals. The 30
# pairs cluster at four rounded (x_ast, y_ast) locations; one location (6.38,
# 0.98) accounts for 16 pairs and another (9.63, 0.74) for 10. 
subset(as.data.frame(with(
  predictive_LUAD_regulon, table(x_ast = x_ast, y_ast = y_ast)
)), Freq > 0)
#                x_ast             y_ast Freq
# 4   9.62900372116548 0.735698754840031   10
# 5  0.340095400071334 0.808916833196976    2
# 11  8.88915985915088 0.973936201830668    2
# 14   6.3833249278841 0.984434665528426   16

# The 30 pairs involve 24 distinct TFs and 14 distinct TGs; fewer nodes than
# pairs show that several regulators share targets or regulate more than one gene.
length(unique(predictive_LUAD_regulon$TF)) # [1] 24
length(unique(predictive_LUAD_regulon$TG)) # [1] 14

# All Delta values are negative (from -0.168 to -0.007), independently confirming
# that every equilibrium is a stable focus. The small magnitudes sit close to the
# focus/node boundary (Delta = 0), indicating weakly oscillatory rather than
# strongly cyclic convergence.
table(round(predictive_LUAD_regulon$Delta, digits = 3))
# -0.168 -0.144 -0.125 -0.108 -0.107 -0.093 -0.089 -0.068 -0.066 -0.065 -0.064 -0.063  -0.06 -0.057 -0.055 -0.051  -0.05 -0.048 -0.047 -0.045 -0.043 -0.029 -0.022 -0.007 
#      1      1      1      1      1      1      1      1      1      1      1      1      1      3      3      1      1      1      1      2      2      1      1      1 

# Normalised RMSE of the TFE (TF) fit; smaller is better. The median is 0.259,
# with a long upper tail (max 0.792), so fit quality is uneven across TFs.
summary(predictive_LUAD_regulon$nrmse_tfe)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.08434 0.16319 0.25869 0.28398 0.36722 0.79236 

# Normalised RMSE of the TGE (TG) fit; the median of 0.124 and max of 0.388 are
# both lower than for TFE, so the target-gene trajectories are fitted more tightly.
summary(predictive_LUAD_regulon$nrmse_tge)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.08033 0.10452 0.12416 0.14423 0.17779 0.38848 

# Spearman correlation of the TFE fit with observations; larger is better. The
# median is 0.313 and the range is wide (0.075-0.911), so concordance is modest
# on average and varies strongly across pairs.
summary(predictive_LUAD_regulon$cor_tfe)
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.0750  0.1866 0.3125  0.3389  0.4473  0.9107 

# Spearman correlation of the TGE fit with observations; larger is better. The
# median of 0.364 is slightly above the TFE median (0.313), while the narrower
# range (0.021-0.539) shows the target-gene concordance is more concentrated.
summary(predictive_LUAD_regulon$cor_tge)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.02143 0.11786 0.36429 0.29179 0.38839 0.53929

# Upstream static pGRN importance from scDARI; larger is better. The median is
# 0.385, showing the retained pairs span a broad range of prior evidence.
summary(predictive_LUAD_regulon$pGRN_IS)
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.1035  0.2645  0.3853  0.4035  0.5157  0.7328 

# Integrated score combining the four fit percentile ranks and pGRN_IS; larger is
# better. The median of 0.537 sits above the midpoint, so the regulon is, on
# balance, drawn from the stronger half of the candidate ranking.
summary(predictive_LUAD_regulon$IS)
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.2322  0.3926  0.5373  0.4928  0.5904  0.7375 

# TF-side survival tiers. The seven TFs with features="high" have adverse high
# expression and coincide exactly with the seven TFs that pass the plotting gate.
sort(unique(predictive_LUAD_regulon[predictive_LUAD_regulon$TF_features == "high", "TF"]))
# [1] "BANF1"   "ERF"     "HNRNPL"  "KLF4"    "PPP2R1A" "SUPT16H" "YAP1"   

# TFs with a saved KM curve (both RMST and log-rank significant); same seven.
sort(unique(predictive_LUAD_regulon[predictive_LUAD_regulon$TF_plot == "TRUE", "TF"]))
# [1] "BANF1"   "ERF"     "HNRNPL"  "KLF4"    "PPP2R1A" "SUPT16H" "YAP1"   

# TFs nominally significant at the raw p level: eight, adding CEBPB, which does
# not meet the plotting gate.
sort(unique(predictive_LUAD_regulon[predictive_LUAD_regulon$TF_sig_raw == "TRUE", "TF"]))
# [1] "BANF1"   "CEBPB"   "ERF"     "HNRNPL"  "KLF4"    "PPP2R1A" "SUPT16H" "YAP1"   

# TFs robust after BH: only ERF, the single TF-side core conclusion.
sort(unique(predictive_LUAD_regulon[predictive_LUAD_regulon$TF_sig_BH == "TRUE", "TF"]))
# [1] "ERF"

# TG-side survival tiers. The six TGs with features="high" coincide with the
# six that pass the plotting gate and the six raw-significant TGs.
sort(unique(predictive_LUAD_regulon[predictive_LUAD_regulon$TG_features == "high", "TG"]))
# [1] "ALKBH5"  "BAZ1B"   "CALM3"   "LRP10"   "STK26"   "TSC22D2"

# TGs with a saved KM curve; same six.
sort(unique(predictive_LUAD_regulon[predictive_LUAD_regulon$TG_plot == "TRUE", "TG"]))
# [1] "ALKBH5"  "BAZ1B"   "CALM3"   "LRP10"   "STK26"   "TSC22D2"

# TGs nominally significant at the raw p level; same six.
sort(unique(predictive_LUAD_regulon[predictive_LUAD_regulon$TG_sig_raw == "TRUE", "TG"]))
# [1] "ALKBH5"  "BAZ1B"   "CALM3"   "LRP10"   "STK26"   "TSC22D2"

# TGs robust after BH: three (ALKBH5, CALM3, LRP10), the TG-side core conclusion;
# BAZ1B, STK26 and TSC22D2 remain exploratory.
sort(unique(predictive_LUAD_regulon[predictive_LUAD_regulon$TG_sig_BH == "TRUE", "TG"]))
# [1] "ALKBH5" "CALM3"  "LRP10" 

# The 12 pairs with a raw-significant TF; this is the exploratory TF-edge set.
predictive_LUAD_regulon[predictive_LUAD_regulon$TF_sig_raw == "TRUE", "pair"]
# [1] "BANF1_to_POR"      "BANF1_to_BAZ1B"    "CEBPB_to_BAZ1B"    "YAP1_to_POR"       "SUPT16H_to_SF3B6"  "ERF_to_ERGIC3"     "SUPT16H_to_BAZ1B" 
# [8] "ERF_to_SORL1"      "HNRNPL_to_TMEM256" "KLF4_to_YIPF5"     "PPP2R1A_to_LPGAT1" "KLF4_to_ARF5" 

# The two pairs with a BH-robust TF (both ERF edges); the core TF-side edges.
predictive_LUAD_regulon[predictive_LUAD_regulon$TF_sig_BH == "TRUE", "pair"]
# [1] "ERF_to_ERGIC3" "ERF_to_SORL1" 

# The 21 pairs with a raw-significant TG; BAZ1B alone appears in many of them,
# reflecting its high connectivity rather than stronger individual evidence.
predictive_LUAD_regulon[predictive_LUAD_regulon$TG_sig_raw == "TRUE", "pair"]
#  [1] "CHD1_to_BAZ1B"    "IRF1_to_BAZ1B"    "NR2F6_to_BAZ1B"   "CSDE1_to_BAZ1B"   "GTF2A2_to_BAZ1B"  "BANF1_to_BAZ1B"   "CEBPB_to_BAZ1B"  
#  [8] "DDX21_to_BAZ1B"   "ZFP36L2_to_LRP10" "GTF2B_to_BAZ1B"   "DRAP1_to_BAZ1B"   "SMARCA5_to_BAZ1B" "XRCC6_to_BAZ1B"   "JUN_to_CALM3"    
# [15] "HSPA1A_to_CALM3"  "SUPT16H_to_BAZ1B" "ATF3_to_CALM3"    "HES1_to_ALKBH5"   "FOS_to_STK26"     "JUN_to_STK26"     "DDX21_to_TSC22D2"

# The five pairs with a BH-robust TG (one LRP10, three CALM3, one ALKBH5);
# the core TG-side edges.
predictive_LUAD_regulon[predictive_LUAD_regulon$TG_sig_BH == "TRUE", "pair"]
# [1] "ZFP36L2_to_LRP10" "JUN_to_CALM3"     "HSPA1A_to_CALM3"  "ATF3_to_CALM3"    "HES1_to_ALKBH5"  

# Summary of the diagnostic block. The 30 pairs are homogeneous on the dynamics
# QC (all converged, all stable focus, all Delta < 0). Seven pairs have a
# BH-robust endpoint (two ERF edges plus five TG edges) and form the core
# evidence; the remaining pairs are nominally associated and stay exploratory.
# These remain univariable expression-OS associations and do not establish
# independent prognostic effects.
# ----------------------------------------------------------------------


# ============================================================================
# Funnel narrative: how the 94 edges, TFs and TGs are narrowed to the node
# tiers used by the regulatory network and the gene-pathway network below.
# ----------------------------------------------------------------------------
# Upstream (Scripts 1-2). scDARI is applied to the LUAD single-cell data
# (GSE353299). Every candidate TF -> TG pair is fitted with the continuous
# two-dimensional ODE and passes the dynamics-based quality control:
#   1. the trajectory must converge to an interior equilibrium (continuous
#      status "converged"; to_boundary, slow and extreme are excluded);
#   2. the equilibrium must be stable (a stable focus or stable node; unstable
#      equilibria are excluded);
#   3. pairs are ranked by the integrated score IS and truncated.
# The retained set is 94 pairs, all converged and all stable foci.
#
# Gene sets in this script (Part 1). The 94 pairs give 72 unique TFs, 42 unique
# TGs and a union of 114 genes. No gene is both a TF and a TG, so the two roles
# sum exactly to the union. SYMBOL -> ENTREZID mapping (Part 2) recovers one
# legacy symbol through the ALIAS fallback and loses no gene (114 mapped).
#
# Independent-cohort survival (Part 6). The 114 genes are matched to bulk
# TCGA-LUAD; 71 TF and 41 TG (112 genes) are available. Each gene is tested on
# the same 479 patients split at the expression median. Two fixed gates then
# define the three evidence tiers, and the tiers are derived only from this
# independent cohort, so highlighting nodes is not circular with the
# single-cell network:
#   Tier 1 (4 genes): the RMST p survives the across-gene BH correction
#      (FDR < 0.05). One TF, ERF; three TGs, ALKBH5, CALM3 and LRP10.
#   Tier 2 (9 genes): RMST is nominally significant, fails BH, but the
#      concordant log-rank test is significant. Six TFs (BANF1, HNRNPL, KLF4,
#      PPP2R1A, SUPT16H, YAP1) and three TGs (BAZ1B, STK26, TSC22D2).
#   Tier 3 (6 genes): RMST is nominally significant but the log-rank gate is
#      not met (or the direction is low). Five TFs (CEBPB, XRCC5, HDGF, CD74,
#      TOP1) and one TG (LRRC59).
# The 4 + 9 + 6 tiers cover the 19 genes with a raw RMST p < 0.05; the other
# tested genes are unmarked. The same statistics also define the 30-pair
# predictive_LUAD_regulon (edges touching a complete-case gene) and its seven
# core edges (edges touching a Tier 1 gene). All statements remain univariate
# expression-OS associations: genes are survival-associated, not independent
# prognostic factors, and enrichment supplies pathway-level plausibility only.
# ============================================================================

# Palette. The seven colour groups are assigned together for high
# discrimination: node fill and text keep the TF blue / TG red families, the
# edges move to a slate grey distinct from the silver ring, and the pathway
# nodes move to teal so the gold ring is unambiguous.
pal <- list(
  tf_fill = "#2B6CB0", tg_fill = "#C53030",
  tf_txt  = "#1F4E79", tg_txt  = "#8C2F2F",
  net_edge = "#6E7A8C", cnet_edge = "#9AA7B8",
  path_fill = "#2A9D8F", path_txt = "#1F6F66", path_lab = "#E3F2F0",
  gold = "#D9A408", silver = "#C7CFD8", bronze = "#B5762E"
)

# Build the three tiers from the fixed statistics. When survival is
# unavailable, an empty table leaves every node on its default style.
if (survival_ok) {
  tier_dt <- copy(mt_dt)
  tier_dt[, tier := NA_integer_]
  tier_dt[sig_BH == TRUE, tier := 1L]
  tier_dt[is.na(tier) & sig_raw == TRUE & !is.na(logrank_p) &
            logrank_p < p_value_threshold, tier := 2L]
  tier_dt[is.na(tier) & sig_raw == TRUE, tier := 3L]
  stopifnot(setequal(tier_dt[tier == 1L, gene],
                     c("ERF", "ALKBH5", "CALM3", "LRP10")))
  stopifnot(setequal(tier_dt[tier == 2L, gene],
                     c("BANF1", "HNRNPL", "KLF4", "PPP2R1A", "SUPT16H",
                       "YAP1", "BAZ1B", "STK26", "TSC22D2")))
  stopifnot(setequal(tier_dt[tier == 3L, gene],
                     c("CEBPB", "XRCC5", "HDGF", "CD74", "TOP1", "LRRC59")))
  stopifnot(sum(!is.na(tier_dt$tier)) == 19L)
} else {
  tier_dt <- data.table(gene = character(), tier = integer())
}
fwrite(tier_dt, file.path(out_tables, "node_tier.csv"))
tier_dt
# Indices: <sig_raw>, <gene_type>, <sig_BH>, <tier>
#         gene gene_type      rmst_p  rmst_p_BH direction   logrank_p sig_raw sig_BH  tier
#       <char>    <char>       <num>      <num>    <char>       <num>  <lgcl> <lgcl> <int>
#   1:     ERF        TF 0.001287276 0.03806437      high 0.003631237    TRUE   TRUE     1
#   2: PPP2R1A        TF 0.002768008 0.06200338      high 0.003226652    TRUE  FALSE     2
#   3:    KLF4        TF 0.004894920 0.09137185      high 0.042351494    TRUE  FALSE     2
#   4:   CEBPB        TF 0.007209993 0.09590662      high 0.050784567    TRUE  FALSE     3
#   5:   BANF1        TF 0.007706782 0.09590662      high 0.005156668    TRUE  FALSE     2
#  ---                                                                                    
# 108:    SNX3        TG 0.853129519 0.92543599      <NA>          NA   FALSE  FALSE    NA
# 109:   BCL7C        TG 0.927648544 0.97457775      <NA>          NA   FALSE  FALSE    NA
# 110: PPP1R11        TG 0.931069811 0.97457775      <NA>          NA   FALSE  FALSE    NA
# 111:  PIK3R3        TG 0.976305314 0.99405632      <NA>          NA   FALSE  FALSE    NA
# 112:     POR        TG 0.998073679 0.99807368      <NA>          NA   FALSE  FALSE    NA

# Map a tier number to the medal ring name.
ring_name <- function(tier) {
  if (all(is.na(tier))) return(rep(NA_character_, length(tier)))
  c("1" = "gold", "2" = "silver", "3" = "bronze")[as.character(tier)]
}


# ============================================================================
# Part 7: TF -> TG directed regulatory network
# ============================================================================
message("\n========== Part 7: TF-TG regulatory network ==========")

# 7.1 Edge table: from = TF, to = TG; weight = IS (higher = stronger evidence).
edges <- metrics_df[, .(from = TF, to = TG, weight = IS, pgrn = pGRN_IS)]

# 7.2 Node table with the role, degree and evidence tier.
node_names <- unique(c(edges$from, edges$to))
nodes <- data.table(
  name = node_names,
  type = ifelse(node_names %in% tf_vec, "TF", "TG"))
g0 <- graph_from_data_frame(edges[, .(from, to)])
deg <- data.table(name = names(degree(g0)), degree = degree(g0))
nodes <- merge(nodes, deg, by = "name")
nodes <- merge(nodes, tier_dt[, .(name = gene, tier)], by = "name", all.x = TRUE)
# Non-tier nodes keep a ring identical to their fill so they read as solid;
# tiered nodes receive the gold, silver or bronze outline.
nodes[, ring := ifelse(is.na(tier), type, ring_name(tier))]

# 7.3 Directed tidygraph object.
grn_graph <- tbl_graph(nodes = nodes, edges = edges[, .(from, to, weight)],
                       directed = TRUE)

# Reading the figure. Arrows point from a TF to a target gene. Edge width and
# transparency encode IS; node size encodes degree. The medal outline marks
# external survival evidence: gold (Tier 1, FDR), silver (Tier 2, nominal with
# a concordant log-rank test) and bronze (Tier 3, nominal without the
# log-rank gate). A high-degree node is not automatically a high tier, so hub
# connectivity is not confused with clinical robustness. The FR layout is
# descriptive and does not by itself prove regulation.
r <- run_safe("regulatory network", {
  set.seed(GLOBAL_SEED)
  size_range <- c(0.5, 2.0)

  grn_graph <- grn_graph %>%
    activate(nodes) %>%
    mutate(node_size = scales::rescale(degree, to = size_range)) %>%
    activate(edges) %>%
    mutate(cap = circle(0.5 * .N()$node_size[to], "mm"))

  net <- ggraph(grn_graph, layout = "fr") +
    geom_edge_link(aes(width = weight, alpha = weight, end_cap = cap),
                   arrow = grid::arrow(length = grid::unit(0.6, "mm"),
                                      type = "closed"),
                   color = pal$net_edge) +
    geom_node_point(aes(fill = type, color = ring, size = degree),
                    shape = 21, stroke = 0.6) +
    geom_node_text(aes(label = name),
                   data = function(d) d[d$type == "TF", ],
                   repel = TRUE, size = 0.9, max.overlaps = 25,
                   color = pal$tf_txt,
                   force = 0.3, force_pull = 5,
                   box.padding = grid::unit(0.1, "lines")) +
    geom_node_text(aes(label = ifelse(degree >= 2, name, "")),
                   data = function(d) d[d$type == "TG", ],
                   repel = TRUE, size = 0.9, max.overlaps = 25,
                   color = pal$tg_txt,
                   force = 0.3, force_pull = 5,
                   box.padding = grid::unit(0.1, "lines")) +
    scale_edge_width(range = c(0.2, 0.6), name = "IS") +
    scale_edge_alpha(range = c(0.4, 0.9), name = "IS") +
    scale_size_continuous(name = "Degree", range = size_range,
                          breaks = c(1, 5, 9, 13),
                          labels = c("1", "5", "9", "13")) +
    scale_fill_manual(values = c("TF" = pal$tf_fill, "TG" = pal$tg_fill),
                      name = "Node") +
    scale_color_manual(
      values = c("TF" = pal$tf_fill, "TG" = pal$tg_fill,
                 "gold" = pal$gold, "silver" = pal$silver,
                 "bronze" = pal$bronze),
      breaks = c("gold", "silver", "bronze"),
      labels = c("Tier 1: FDR < 0.05",
                 "Tier 2: nominal, log-rank < 0.05",
                 "Tier 3: nominal, log-rank not met"),
      name = "Evidence tier") +
    theme_void() +
    theme(legend.position = "right",
          legend.title = element_text(size = 4.0, margin = margin(b = 1)),
          legend.text  = element_text(size = 3.5),
          legend.box.spacing = grid::unit(0, "pt"),
          legend.spacing.x = grid::unit(0, "pt"),
          legend.spacing.y = grid::unit(3, "pt"),
          legend.key.height = grid::unit(8, "pt"),
          legend.key.width  = grid::unit(4, "pt"))
  ggsave(file.path(out_figures, "regulatory_network.png"),
         plot = net, width = 2.2, height = 1.9, dpi = cfg$dpi)
})

fwrite(edges, file.path(out_tables, "network_edges.csv"))
fwrite(nodes, file.path(out_tables, "network_nodes.csv"))

head(edges)
#      from     to    weight      pgrn
#    <char> <char>     <num>     <num>
# 1:   NPM1  SUSD6 0.8150083 0.5657823
# 2:   CHD1  BAZ1B 0.7374704 0.4929075
# 3:   IRF1  BAZ1B 0.7116246 0.5673824
# 4:  BANF1    POR 0.6967906 0.6598789
# 5:  NR2F6  BAZ1B 0.6549689 0.3859557
# 6:  CSDE1  BAZ1B 0.6442042 0.4432431

nodes
# Key: <name>
#         name   type degree  tier   ring
#       <char> <char>  <num> <int> <char>
#   1:  ALKBH5     TG      1     1   gold
#   2:    ARF5     TG      1    NA     TG
#   3:   ASH1L     TF      1    NA     TF
#   4:     ASL     TG      1    NA     TG
#   5:    ATF3     TF      1    NA     TF
#  ---                                   
# 110:     YY1     TF      1    NA     TF
# 111:  ZBTB44     TF      2    NA     TF
# 112: ZFP36L2     TF      3    NA     TF
# 113:  ZNF281     TF      1    NA     TF
# 114:  ZNF593     TF      1    NA     TF

# ============================================================================
# Part 8: Gene-pathway concept network (cnet)
# ============================================================================
message("\n========== Part 8: gene-pathway cnet network ==========")

# Pathway selection: the 12 focus theme representatives from Part 5.
cnet_dt <- copy(bubble_dt)
stopifnot("geneID" %in% names(cnet_dt))
cnet_dt[, pathway := paste0(source, ": ", Description)]
cnet_dt <- cnet_dt[, .(pathway, geneID, p.adjust)]

# Split each pathway's geneID into a long membership table and keep genes in
# the current gene set.
cnet_edges <- cnet_dt[, .(gene = unlist(strsplit(geneID, "/"))), by = pathway]
cnet_edges <- unique(cnet_edges)
cnet_edges <- cnet_edges[gene %in% gene_symbols]
path_nodes <- unique(cnet_edges$pathway)
gene_nodes <- unique(cnet_edges$gene)
cnet_nodes <- data.table(
  name = c(path_nodes, gene_nodes),
  kind = factor(c(rep("Pathway", length(path_nodes)),
                  ifelse(gene_nodes %in% tf_vec, "TF", "TG")),
                levels = c("TF", "TG", "Pathway")))
cnet_nodes <- merge(cnet_nodes, tier_dt[, .(name = gene, tier)],
                    by = "name", all.x = TRUE)
# Genes and pathways keep the default white outline; tiered genes receive a
# medal outline overlaid below.
cnet_nodes[, ring := ifelse(is.na(tier), "white", ring_name(tier))]
cnet_graph <- tbl_graph(nodes = cnet_nodes,
                        edges = cnet_edges[, .(from = pathway, to = gene)],
                        directed = FALSE)

# ===== Tunable parameters (kept from the established settings) =====
net_layout <- "kk"
fig_w <- 2.4; fig_h <- 2.1; edge_exp <- 0.02
# Extra lower expansion reserves a clean band for the two-row combined legend
# so it never overlaps pathway labels or nodes.
bottom_exp <- 0.26
node_size_path <- 2.0; node_size_gene <- 1.0
edge_alpha <- 0.6; edge_width <- 0.5
label_size <- 1.0; label_force <- 8; label_pull <- 1
label_boxpad <- 0.12; label_pad <- 0.08; label_radius <- 0.1
label_fill_alpha <- 0.5; path_wrap_width <- 18
legend_lwd <- 0.2; legend_box_spacing <- 2

prettify_path <- function(x) {
  x[x == "Hallmark: HALLMARK_TNFA_SIGNALING_VIA_NFKB"] <-
    "Hallmark: TNFA Signaling via NFKB"
  x[x == "Hallmark: HALLMARK_MYC_TARGETS_V1"] <-
    "Hallmark: MYC targets V1"
  x[x == "Hallmark: HALLMARK_UV_RESPONSE_DN"] <-
    "Hallmark: UV response DN"
  x
}
wrap_text2 <- function(x, width) {
  words <- strsplit(x, "\\s+")[[1]]
  hard <- unlist(lapply(words, function(w) {
    if (nchar(w) <= width) w
    else substring(w, seq(1, nchar(w), width),
                   pmin(seq(width, nchar(w) + width, width), nchar(w)))
  }))
  lines <- character(0); cur <- ""
  for (w in hard) {
    if (nchar(cur) == 0) cur <- w
    else if (nchar(cur) + 1 + nchar(w) <= width) cur <- paste(cur, w)
    else { lines <- c(lines, cur); cur <- w }
  }
  paste(c(lines, cur), collapse = "\n")
}
wrap_vec2 <- function(x, width)
  vapply(x, wrap_text2, character(1), width = width, USE.NAMES = FALSE)

cnet_graph <- cnet_graph %>%
  activate(nodes) %>%
  mutate(display = ifelse(kind == "Pathway",
                          wrap_vec2(prettify_path(name), path_wrap_width), name))

# Reading the figure. Large teal nodes are the 12 focus pathways with teal
# labels; smaller nodes are genes (blue TF, red TG). A slate link means the
# gene belongs to that pathway. Tiered genes carry a gold, silver or bronze
# outline with the same evidence meaning as Part 7. A gene linked to several
# pathway nodes is shared across themes, while a gene tied to one node is
# pathway-specific. The network is undirected and shows membership, not the
# direction of regulation.
r <- run_safe("cnet network", {
  set.seed(GLOBAL_SEED)
  raw_lay <- create_layout(cnet_graph, layout = net_layout)
  norm01 <- function(v) (v - min(v)) / (max(v) - min(v))
  lay_df <- data.frame(x = norm01(raw_lay$x), y = norm01(raw_lay$y))

  cnet <- ggraph(cnet_graph, layout = lay_df) +
    geom_edge_link(color = pal$cnet_edge, alpha = edge_alpha, width = edge_width) +
    geom_node_point(aes(fill = kind, size = kind),
                    shape = 21, color = "white", stroke = 0.3) +
    geom_node_point(aes(fill = kind, color = ring, size = kind),
                    data = function(d) d[!is.na(d$tier), ],
                    shape = 21, stroke = 0.6) +
    geom_node_text(aes(label = display, color = kind),
                   data = function(d) d[d$kind %in% c("TF", "TG"), ],
                   repel = TRUE, size = label_size, max.overlaps = 30,
                   force = label_force, force_pull = label_pull,
                   box.padding = grid::unit(label_boxpad, "lines")) +
    geom_node_label(aes(label = display),
                    data = function(d) d[d$kind == "Pathway", ],
                    repel = TRUE, size = label_size, max.overlaps = 30,
                    color = pal$path_txt,
                    fill = scales::alpha(pal$path_lab, label_fill_alpha),
                    linewidth = 0.25,
                    label.padding = grid::unit(label_pad, "lines"),
                    label.r = grid::unit(label_radius, "lines"),
                    force = label_force, force_pull = label_pull,
                    box.padding = grid::unit(label_boxpad, "lines")) +
    scale_fill_manual(values = c("TF" = pal$tf_fill, "TG" = pal$tg_fill,
                                 "Pathway" = pal$path_fill), name = NULL) +
    scale_color_manual(
      values = c("white" = "white", "gold" = pal$gold,
                 "silver" = pal$silver, "bronze" = pal$bronze,
                 "TF" = pal$tf_txt, "TG" = pal$tg_txt),
      breaks = c("gold", "silver", "bronze"),
      labels = c("Tier 1: FDR < 0.05",
                 "Tier 2: nominal, log-rank < 0.05",
                 "Tier 3: nominal, log-rank not met"),
      name = NULL) +
    scale_size_manual(values = c("TF" = node_size_gene, "TG" = node_size_gene,
                                 "Pathway" = node_size_path), guide = "none") +
    scale_x_continuous(expand = expansion(mult = edge_exp)) +
    scale_y_continuous(expand = expansion(mult = c(edge_exp, bottom_exp))) +
    guides(fill = guide_legend(nrow = 1, order = 1),
           color = guide_legend(nrow = 1, order = 2)) +
    theme_void() +
    theme(legend.position = "inside",
          legend.position.inside = c(0.5, 0.0),
          legend.justification.inside = c("center", "bottom"),
          # Stack the role row and the medal row inside one bordered box.
          legend.box = "vertical",
          legend.box.just = "center",
          legend.box.spacing = grid::unit(legend_box_spacing, "pt"),
          legend.box.background = element_rect(fill = "white", color = "black",
                                               linewidth = legend_lwd),
          legend.background = element_blank(),
          legend.margin = margin(t = 1, r = 3, b = 1, l = 3, unit = "pt"),
          legend.text = element_text(size = 3.5),
          legend.spacing.x = grid::unit(2, "pt"),
          legend.key.height = grid::unit(8, "pt"),
          legend.key.width  = grid::unit(4, "pt"))
  ggsave(file.path(out_figures, "cnet_pathway_gene.png"),
         plot = cnet, width = fig_w, height = fig_h, dpi = cfg$dpi)
})

fwrite(cnet_edges, file.path(out_tables, "cnet_edges.csv"))

head(cnet_edges)
#                                       pathway   gene
#                                        <char> <char>
# 1: Hallmark: HALLMARK_TNFA_SIGNALING_VIA_NFKB   IRF1
# 2: Hallmark: HALLMARK_TNFA_SIGNALING_VIA_NFKB  CEBPB
# 3: Hallmark: HALLMARK_TNFA_SIGNALING_VIA_NFKB  NFKB1
# 4: Hallmark: HALLMARK_TNFA_SIGNALING_VIA_NFKB    JUN
# 5: Hallmark: HALLMARK_TNFA_SIGNALING_VIA_NFKB    FOS
# 6: Hallmark: HALLMARK_TNFA_SIGNALING_VIA_NFKB   ATF3

# ============================================================================
# Closing: summarise the runtime environment and save the workspace
# ============================================================================
message("\nAll analyses finished. Output directory: ", normalizePath(out_root))
# All analyses finished. Output directory: /mnt/i/scDARI_Paper/5-apply/biological_interpretation

# Save the complete workspace so it can be restored, checked or extended in R later.
save.image(file.path(out_root, "analysis_workspace.RData"))

# Print a concise session summary (R version, platform, key packages) to the log
# for reproducibility and traceability.
message("Session info:")
print(sessionInfo())
# Session info:
# R version 4.4.1 (2024-06-14)
# Platform: x86_64-pc-linux-gnu
# Running under: Ubuntu 22.04.5 LTS
# 
# Matrix products: default
# BLAS:   /usr/local/lib/R/lib/libRblas.so 
# LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/liblapack.so.3;  LAPACK version 3.10.0
# 
# locale:
#  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8        LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C           LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
# 
# time zone: Asia/Shanghai
# tzcode source: system (glibc)
# 
# attached base packages:
# [1] stats4    stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#  [1] survRM2_1.0-4          stringr_1.6.0          survminer_0.5.1        ggpubr_0.6.1           survival_3.8-3         igraph_2.0.3          
#  [7] ggraph_2.2.2           tidygraph_1.3.1        msigdbr_26.1.1         ReactomePA_1.50.0      DOSE_4.0.1             GO.db_3.20.0          
# [13] org.Hs.eg.db_3.20.0    AnnotationDbi_1.68.0   IRanges_2.40.1         S4Vectors_0.44.0       Biobase_2.66.0         BiocGenerics_0.52.0   
# [19] clusterProfiler_4.10.1 ggrepel_0.9.8          ggplot2_4.0.3          data.table_1.18.6.1   
# 
# loaded via a namespace (and not attached):
#   [1] RColorBrewer_1.1-3      rstudioapi_0.17.1       jsonlite_2.0.0          magrittr_2.0.4          ggtangle_0.0.7          farver_2.1.2           
#   [7] ragg_1.4.0              fs_2.1.0                zlibbioc_1.52.0         vctrs_0.7.3             memoise_2.0.1           ggtree_3.14.0          
#  [13] rstatix_0.7.2           curl_6.4.0              broom_1.0.8             Formula_1.2-5           gridGraphics_0.5-1      plyr_1.8.9             
#  [19] zoo_1.8-14              cachem_1.1.0            commonmark_2.0.0        lifecycle_1.0.5         pkgconfig_2.0.3         gson_0.1.0             
#  [25] Matrix_1.7-6            R6_2.6.1                fastmap_1.2.0           GenomeInfoDbData_1.2.13 digest_0.6.37           aplot_0.2.8            
#  [31] enrichplot_1.26.6       patchwork_1.3.1         textshaping_1.0.1       RSQLite_2.4.1           labeling_0.4.3          km.ci_0.5-6            
#  [37] httr_1.4.7              polyclip_1.10-7         abind_1.4-8             compiler_4.4.1          bit64_4.6.0-1           withr_3.0.2            
#  [43] graphite_1.52.0         S7_0.2.0                backports_1.5.0         BiocParallel_1.40.2     carData_3.0-5           viridis_0.6.5          
#  [49] DBI_1.2.3               ggforce_0.5.0           R.utils_2.13.0          ggsignif_0.6.4          MASS_7.3-66             rappdirs_0.3.3         
#  [55] tools_4.4.1             otel_0.2.0              ape_5.8-1               R.oo_1.27.1             glue_1.8.0              nlme_3.1-168           
#  [61] GOSemSim_2.32.0         gridtext_0.1.5          grid_4.4.1              reshape2_1.4.4          fgsea_1.32.4            generics_0.1.4         
#  [67] gtable_0.3.6            KMsurv_0.1-6            R.methodsS3_1.8.2       tidyr_1.3.1             xml2_1.3.8              car_3.1-3              
#  [73] XVector_0.46.0          markdown_2.0            pillar_1.11.1           yulab.utils_0.2.0       splines_4.4.1           ggtext_0.1.2           
#  [79] dplyr_1.1.4             tweenr_2.0.3            treeio_1.30.0           lattice_0.22-7          bit_4.6.0               tidyselect_1.2.1       
#  [85] Biostrings_2.74.1       reactome.db_1.89.0      knitr_1.52              gridExtra_2.3           litedown_0.9            xfun_0.56              
#  [91] graphlayouts_1.2.2      stringi_1.8.7           UCSC.utils_1.2.0        lazyeval_0.2.2          ggfun_0.2.0             evaluate_1.0.4         
#  [97] codetools_0.2-20        tibble_3.3.1            qvalue_2.38.0           graph_1.84.1            BiocManager_1.30.27     ggplotify_0.1.2        
# [103] cli_3.6.6               systemfonts_1.3.1       xtable_1.8-4            survMisc_0.5.6          dichromat_2.0-0.1       Rcpp_1.1.0             
# [109] GenomeInfoDb_1.42.3     png_0.1-8               parallel_4.4.1          assertthat_0.2.1        blob_1.2.4              viridisLite_0.4.2      
# [115] tidytree_0.4.6          scales_1.4.0            purrr_1.2.2             crayon_1.5.3            rlang_1.3.0             cowplot_1.2.0          
# [121] fastmatch_1.1-6         KEGGREST_1.46.0 

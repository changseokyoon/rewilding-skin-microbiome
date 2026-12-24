# Shared helpers for the analysis notebooks (01-05). Packages are attached in each notebook's first chunk.

COHORTS <- c("Cohort A", "Cohort B", "Cohort C")
GROUPS  <- c("Rewilded", "Lab")
STAGES  <- c("Initial", "Final")
RANKS   <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
MAIN_PHYLA <- list(`16S`  = c("Bacteroidota", "Bacillota", "Actinomycetota", "Pseudomonadota"),
                   `ITS1` = c("Ascomycota", "Basidiomycota"))
SEED <- 123

# ---- Data -------------------------------------------------------------------------
# One marker ("16S" or "ITS1") as a list: counts (ASV x library), tax (one row per ASV), meta (one row per library).
# Only libraries retained for analysis are in the count tables. depth = reads of the library in the analysed table.
load_marker <- function(marker, data_dir = "../data") {
  counts <- as.matrix(read.csv(gzfile(file.path(data_dir, sprintf("asv_counts_%s.csv.gz", marker))),
                               row.names = 1, check.names = FALSE))
  tax  <- read.csv(file.path(data_dir, sprintf("asv_taxonomy_%s.csv", marker)), row.names = 1,
                   na.strings = "", stringsAsFactors = FALSE)
  meta <- read.csv(file.path(data_dir, "sample_metadata.csv"), na.strings = "", stringsAsFactors = FALSE)
  meta <- meta[match(colnames(counts), meta$library_id), ]
  rownames(meta) <- meta$library_id
  stopifnot(!anyNA(meta$library_id), identical(rownames(tax), rownames(counts)))
  meta$cohort    <- factor(meta$cohort, COHORTS)
  meta$group     <- factor(meta$group, GROUPS)
  meta$timepoint <- factor(meta$timepoint, c("Pre-acclimation", STAGES))
  meta$cage_id   <- ifelse(is.na(meta$cage), NA, paste(meta$cohort, meta$cage, sep = "/"))   # cage within cohort
  meta$depth     <- colSums(counts)
  meta$logdepth  <- log10(meta$depth)
  list(marker = marker, counts = counts, tax = tax, meta = meta)
}

# Keep a set of libraries and, unless drop_empty = FALSE, only the ASVs with reads in them
pick <- function(d, keep, drop_empty = TRUE) {
  keep   <- which(keep)
  counts <- d$counts[, keep, drop = FALSE]
  if (drop_empty) counts <- counts[rowSums(counts) > 0, , drop = FALSE]
  list(marker = d$marker, counts = counts, tax = d$tax[rownames(counts), ], meta = droplevels(d$meta[keep, ]))
}
# Skin swabs at the given timepoints (default: Initial and Final, the main dataset)
skin <- function(d, timepoints = STAGES) pick(d, d$meta$sample_type == "skin" & d$meta$timepoint %in% timepoints)

# ---- Taxon names ------------------------------------------------------------------
# Rank prefixes (p__, g__) removed. Phylum: GTDB / UNITE split suffixes merged (Bacillota_A, Bacillota_I -> Bacillota).
# Genus: bacteria keep the GTDB letter suffix (Pseudomonas_E); fungi lose sub-clade suffixes and "incertae sedis"
# placeholders count as unassigned. ASVs without a genus are labelled "Unclassified <finest assigned rank>".
strip_suffix <- function(x, fungi) {
  pat <- if (fungi) "_(?:[A-Za-z]|[0-9]+)$" else "_(?:[A-Z]|[0-9]+)$"
  repeat { y <- sub(pat, "", x, perl = TRUE); if (identical(y, x)) return(x); x <- y }
}
taxon_labels <- function(tax, marker) {
  fungi <- marker == "ITS1"
  clean <- function(x) {
    x <- sub("^[a-z]__", "", as.character(x))
    x[is.na(x) | x %in% c("", "NA") | (fungi & grepl("incertae_sedis", x, ignore.case = TRUE))] <- NA
    x
  }
  r <- lapply(tax[c("Phylum", "Class", "Order", "Family", "Genus")], clean)
  finest <- dplyr::coalesce(r$Family, r$Order, r$Class, r$Phylum)
  g <- function(x) if (fungi) strip_suffix(x, TRUE) else sub("_[0-9]+$", "", x)
  data.frame(row.names = rownames(tax),
             phylum = strip_suffix(r$Phylum, fungi),
             genus  = ifelse(!is.na(r$Genus), g(r$Genus),
                             ifelse(!is.na(finest), paste("Unclassified", g(finest)), "Unclassified")),
             stringsAsFactors = FALSE)
}

# Collapse ASV counts to genus: ASVs with the same Kingdom-to-Genus lineage are summed (an unassigned genus is its
# own bin within its lineage). Each bin is named after its most abundant ASV. Row order: the position of that ASV
# (position = "top", as phyloseq::tax_glom, used for 16S) or of the bin's first ASV (position = "first", as
# speedyseq::tax_glom, used for ITS1). The order changes no count; it only decides which random draws ALDEx2
# gives to which genus, so it is kept as in the original analysis.
glom_genus <- function(d, position = c("top", "first")) {
  position <- match.arg(position)
  key  <- apply(as.matrix(d$tax[, RANKS[1:6]]), 1, paste, collapse = ";")
  top  <- tapply(seq_along(key), key, function(i) i[which.max(rowSums(d$counts[i, , drop = FALSE]))])
  bins <- names(sort(if (position == "top") top else tapply(seq_along(key), key, min)))
  sums <- rowsum(d$counts, key)[bins, , drop = FALSE]
  rownames(sums) <- rownames(d$counts)[top[bins]]
  tax <- d$tax[top[bins], ]; tax$Species <- NA
  list(marker = d$marker, counts = sums, tax = tax, meta = d$meta)
}

# ---- Alpha diversity --------------------------------------------------------------
alpha_table <- function(d) {
  x <- t(d$counts)
  cbind(d$meta, Shannon = vegan::diversity(x, "shannon"), Simpson = vegan::diversity(x, "simpson"),
        Observed = rowSums(x > 0))
}

# ---- Aitchison distance -----------------------------------------------------------
# ASVs present in >= 5% of libraries, robust CLR of the unrarefied counts (zeros left out), Euclidean distance
aitchison <- function(d, prevalence = 0.05) {
  x <- t(d$counts)
  x <- x[, colSums(x > 0) / nrow(x) >= prevalence, drop = FALSE]
  clr <- vegan::decostand(x, method = "rclr")
  list(clr = clr, dist = as.matrix(dist(clr)))
}

# ---- PERMANOVA respecting housing ---------------------------------------------------
# Mice of both groups shared cages before release, so terms that vary within cages (group, depth, cohort x group)
# are tested by permuting libraries within cage; cohort is constant within a cage and keeps free permutations.
# R2 and F are the same under both schemes; only the p values differ.
adonis_cage <- function(formula, data, cage, permutations = 999, seed = SEED) {
  dmat <- eval(formula[[2]], environment(formula))
  formula[[2]] <- quote(dmat); environment(formula) <- environment()
  set.seed(seed)
  free <- vegan::adonis2(formula, data = data, permutations = permutations, by = "margin")
  set.seed(seed)
  blk  <- vegan::adonis2(formula, data = data, by = "margin",
                         permutations = permute::how(blocks = droplevels(factor(cage)), nperm = permutations))
  within <- !rownames(free) %in% c("cohort", "Residual", "Total")
  free[within, "Pr(>F)"] <- blk[within, "Pr(>F)"]
  free
}

# ---- Dispersion test respecting housing -----------------------------------------------
# df: distance (to the group centroid), group, cohort, cage_id. Statistic: partial F for group from
# lm(distance ~ cohort + group). p value: group labels permuted within cage, p = (#{F_perm >= F_obs} + 1) / (n + 1).
disp_test_cage <- function(df, nperm = 99999, seed = SEED) {
  df$group <- factor(df$group, GROUPS); df$cohort <- droplevels(factor(df$cohort))
  y  <- df$distance
  X0 <- model.matrix(~ cohort, df)
  rss0   <- sum(lm.fit(X0, y)$residuals^2)
  df_res <- length(y) - ncol(X0) - 1
  Fof <- function(g) {
    r <- lm.fit(cbind(X0, as.integer(g == "Rewilded")), y)$residuals
    (rss0 - sum(r^2)) / (sum(r^2) / df_res)
  }
  F0 <- Fof(df$group)
  set.seed(seed)
  P  <- permute::shuffleSet(length(y), nset = nperm, control = permute::how(blocks = droplevels(factor(df$cage_id))))
  Fp <- apply(P, 1, function(i) Fof(df$group[i]))
  em <- with(summary(emmeans::emmeans(lm(distance ~ cohort + group, data = df), ~ group)), setNames(emmean, group))
  data.frame(mean_Rewilded = em[["Rewilded"]], mean_Lab = em[["Lab"]], F = F0, df = paste(1, df_res, sep = "/"),
             p = (sum(Fp >= F0 - 1e-9) + 1) / (nrow(P) + 1), permutations = nrow(P))
}

# ---- ALDEx2 GLM -----------------------------------------------------------------------
# 1,000 Monte Carlo Dirichlet instances, CLR over all features, one linear model per feature and instance
aldex_glm <- function(counts, design, seed = 42) {
  set.seed(seed)
  clr <- ALDEx2::aldex.clr(as.data.frame(counts), design, mc.samples = 1000, denom = "all")
  list(clr = clr, glm = ALDEx2::aldex.glm(clr))     # p.adj = Holm (ALDEx2 default)
}
# One model term of an aldex.glm() result, with the taxonomy of each feature
aldex_term <- function(glm, term, tax) {
  col <- function(x) glm[[paste0(term, ":", x)]]
  data.frame(feature = rownames(glm), estimate = col("Est"), SE = col("SE"), t = col("t.val"), p = col("pval"),
             p_holm = col("pval.padj"), tax[rownames(glm), RANKS[2:6]], row.names = NULL)
}

# ---- Rewilded-exclusive ASVs ------------------------------------------------------------
# Detection, applied to every library: >= min_reads reads AND >= min_ra of the library
presence <- function(counts, min_reads = 10, min_ra = 1e-4)
  (counts >= min_reads) & (sweep(counts, 2, pmax(colSums(counts), 1), "/") >= min_ra)

# Libraries compared: Rewilded mice at Final against every library taken in the facility
# (all mice at Initial, Lab mice at Final).
exclusive_core <- function(d, min_reads = 10, min_ra = 1e-4) {
  d  <- skin(d)
  rw <- d$meta$timepoint == "Final" & d$meta$group == "Rewilded"
  ids <- function(sel) split(d$meta$library_id[sel], d$meta$cohort[sel])
  list(counts = d$counts, tax = d$tax, meta = d$meta,
       relab = sweep(d$counts, 2, colSums(d$counts), "/"),
       detected = presence(d$counts, min_reads, min_ra),
       rewilded = ids(rw), facility = ids(!rw))
}
# ASVs detected in no facility library and in >= min_mice Rewilded mice of every cohort
shared_exclusive <- function(core, min_mice = 2) {
  det <- core$detected
  never <- rownames(det)[rowSums(det[, unlist(core$facility), drop = FALSE]) == 0 &
                         rowSums(det[, unlist(core$rewilded), drop = FALSE]) > 0]
  mice <- do.call(cbind, lapply(core$rewilded, function(ids) rowSums(det[never, ids, drop = FALSE])))
  ra   <- do.call(cbind, lapply(core$rewilded, function(ids) 100 * rowMeans(core$relab[never, ids, drop = FALSE])))
  keep <- rownames(mice)[apply(mice, 1, min) >= min_mice]
  out  <- data.frame(ASV = keep, mice[keep, , drop = FALSE], ra[keep, , drop = FALSE], check.names = FALSE)
  names(out)[-1] <- c(paste("mice,", COHORTS), paste("mean RA %,", COHORTS))
  out$min_RA_cohort <- apply(ra[keep, , drop = FALSE], 1, min)
  out$mean_RA <- 100 * rowMeans(core$relab[keep, unlist(core$rewilded), drop = FALSE])
  out <- cbind(out, core$tax[keep, RANKS[2:7]])
  out <- out[order(-out$min_RA_cohort, -out$mean_RA), ]
  rownames(out) <- NULL
  out
}
# Each cohort's own set: detected in >= prevalence of its Rewilded mice and in none of its facility libraries
cohort_exclusive <- function(core, prevalence = 0.5) {
  lapply(setNames(COHORTS, COHORTS), function(co) {
    keep <- rownames(core$detected)[rowMeans(core$detected[, core$rewilded[[co]], drop = FALSE]) >= prevalence]
    keep[rowSums(core$detected[keep, core$facility[[co]], drop = FALSE]) == 0]
  })
}
# Per-mouse share (%) of the community carried by a set of ASVs (one vector, or a list by cohort)
exclusive_share <- function(core, asvs) {
  do.call(rbind, lapply(COHORTS, function(co) {
    ids <- core$rewilded[[co]]; a <- if (is.list(asvs)) asvs[[co]] else asvs
    data.frame(cohort = co, library_id = ids, mouse_id = core$meta[ids, "mouse_id"], n_asvs = length(a),
               pct = 100 * colSums(core$relab[a, ids, drop = FALSE]), row.names = NULL)
  }))
}

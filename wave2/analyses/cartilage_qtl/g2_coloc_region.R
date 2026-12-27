#!/usr/bin/env Rscript
# Regional, exploratory single-causal-variant screens. No new discovery threshold.
# Required input paths and schema are documented in main(). All scientific inputs
# are read-only. Output is local to REGION_DIR, with a partial table during work.
suppressPackageStartupMessages(library(coloc))
options(warn = 1, digits = 17)

P12 <- c(1e-6, 1e-5, 1e-4)
MIN_COMMON <- 100L
SCHEMA <- c(
  "region_id", "layer", "trait1", "trait2", "nomination", "gene", "model",
  "dataset1", "dataset2", "status", "evidence_label", "prior_role",
  "p1_requested", "p2_requested", "p12_requested", "p1_effective",
  "p2_effective", "p12_effective", "n_common", "n1_region", "n2_region",
  "n_qtl_gene", "n1_valid", "n2_valid", "n_qtl_valid", "PP0", "PP1",
  "PP2", "PP3", "PP4", "PP4_given_H3_H4", "top_variant",
  "top_variant_PP_if_H4", "min_p1", "min_p2", "N1", "N2", "N1_min",
  "N1_max", "N2_min", "N2_max", "case_fraction1", "case_fraction2",
  "N_semantics1", "N_semantics2", "sdY1", "sdY2", "warning_text",
  "message_text", "package_stdout", "error_text", "three_way_coloc",
  "pain_conditioned", "window_status", "coloc_version", "elapsed_seconds"
)

utc <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
clean_text <- function(x) gsub("[\t\r\n]+", " | ", as.character(x))
finite_median <- function(x, positive = TRUE) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x) & (!positive | x > 0)]
  if (length(x)) median(x) else NA_real_
}
finite_min <- function(x) {
  x <- suppressWarnings(as.numeric(x)); x <- x[is.finite(x)]
  if (length(x)) min(x) else NA_real_
}
finite_max <- function(x) {
  x <- suppressWarnings(as.numeric(x)); x <- x[is.finite(x)]
  if (length(x)) max(x) else NA_real_
}

# Small base-R JSON encoder, avoiding a new package dependency on the executor.
json <- function(x) {
  if (is.null(x)) return("null")
  if (is.list(x)) {
    v <- vapply(x, json, character(1))
    if (!is.null(names(x))) return(paste0("{", paste(paste0(vapply(names(x), json, character(1)), ":", v), collapse = ","), "}"))
    return(paste0("[", paste(v, collapse = ","), "]"))
  }
  if (length(x) != 1L) return(paste0("[", paste(vapply(as.list(x), json, character(1)), collapse = ","), "]"))
  if (is.na(x) || (is.numeric(x) && !is.finite(x))) return("null")
  if (is.logical(x)) return(if (x) "true" else "false")
  if (is.numeric(x)) return(format(x, scientific = TRUE, trim = TRUE, digits = 17))
  encodeString(enc2utf8(as.character(x)), quote = '"')
}
write_json <- function(path, x) {
  tmp <- paste0(path, ".tmp")
  writeLines(json(x), tmp, useBytes = TRUE)
  if (!file.rename(tmp, path)) stop("Atomic JSON rename failed: ", path)
}

read_tsv <- function(path, required) {
  if (!file.exists(path)) stop("Input missing: ", path)
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  x <- read.delim(con, stringsAsFactors = FALSE, check.names = FALSE,
                  quote = "", comment.char = "", na.strings = c("NA", "NaN", "", "None", "null"))
  missing <- setdiff(required, names(x))
  if (length(missing)) stop("Missing columns in ", path, ": ", paste(missing, collapse = ","))
  x
}

prepare_table <- function(x, group) {
  original <- nrow(x)
  for (k in intersect(c("beta", "se", "p", "maf", "N", "N_case", "N_control"), names(x)))
    x[[k]] <- suppressWarnings(as.numeric(x[[k]]))
  # Every occurrence of a duplicate key is excluded, including exact duplicates.
  key <- paste(x[[group]], x$variant, sep = "\r")
  duplicate <- duplicated(key) | duplicated(key, fromLast = TRUE)
  valid <- !is.na(x[[group]]) & nzchar(as.character(x[[group]])) &
    !is.na(x$variant) & nzchar(as.character(x$variant)) &
    is.finite(x$beta) & is.finite(x$se) & x$se > 0 &
    is.finite(x$p) & x$p >= 0 & x$p <= 1 &
    is.finite(x$maf) & x$maf > 0 & x$maf <= 0.5
  list(data = x[!duplicate & valid, , drop = FALSE],
       original = original, duplicate_rows_excluded = sum(duplicate),
       invalid_rows_excluded = sum(!valid & !duplicate))
}

empty_row <- function(base, prior12 = NA_real_) {
  r <- as.list(setNames(rep(NA, length(SCHEMA)), SCHEMA))
  r[names(base)] <- base
  r$p1_requested <- 1e-4; r$p2_requested <- 1e-4; r$p12_requested <- prior12
  r$prior_role <- if (is.na(prior12)) NA_character_ else if (prior12 == 1e-5) "MAIN_PRIOR" else "PRIOR_SENSITIVITY"
  r$three_way_coloc <- "NOT_ESTIMATED"
  r$pain_conditioned <- FALSE
  r$window_status <- "FIXED_LAVA_WINDOW_SCREEN_REQUIRES_SIGNAL_WINDOW_REVIEW"
  r$coloc_version <- as.character(utils::packageVersion("coloc"))
  r
}

make_dataset <- function(d, trait, meta, is_qtl = FALSE) {
  if (!nrow(d)) stop("NO_MATCHED_ROWS")
  stopifnot(!anyDuplicated(d$variant))
  ans <- list(snp = as.character(d$variant), beta = d$beta, varbeta = d$se^2, MAF = d$maf)
  if (is_qtl) {
    ans$type <- "quant"; ans$N <- 87
    return(list(data = ans, N = 87, N_min = 87, N_max = 87, s = NA_real_,
                semantics = "SOUTHAM_LOWGRADE_EXPRESSION_DONORS_87", sdY = "ESTIMATED_FROM_BETA_SE_MAF_N", factor = FALSE))
  }
  m <- meta[meta$trait == trait, , drop = FALSE]
  if (nrow(m) != 1L) stop("TRAIT_METADATA_MISSING_OR_DUPLICATED: ", trait)
  kind <- as.character(m$type[[1]])
  if (!(kind %in% c("quant", "cc"))) stop("UNSUPPORTED_TRAIT_TYPE: ", kind)
  ans$type <- kind
  semantics <- as.character(m$N_semantics[[1]])
  factor <- grepl("^(MSK|F[2345]$)", trait) || grepl("WORKING", semantics, ignore.case = TRUE)
  if (kind == "quant") {
    w <- suppressWarnings(as.numeric(m$working_N[[1]]))
    if (factor) {
      if (!is.finite(w) || w <= 0) stop("FACTOR_WORKING_N_UNAVAILABLE")
      n <- w; nmin <- w; nmax <- w
    } else {
      n <- finite_median(d$N); positive <- d$N[is.finite(d$N) & d$N > 0]
      nmin <- finite_min(positive); nmax <- finite_max(positive)
      if (!is.finite(n) || n <= 0) stop("QUANTITATIVE_N_UNAVAILABLE")
    }
    ans$N <- n
    list(data = ans, N = n, N_min = nmin, N_max = nmax, s = NA_real_,
         semantics = semantics, sdY = "ESTIMATED_FROM_BETA_SE_MAF_N", factor = factor)
  } else {
    good <- is.finite(d$N_case) & d$N_case > 0 & is.finite(d$N_control) & d$N_control > 0
    if (!any(good)) stop("SOURCE_CASE_CONTROL_COUNTS_UNAVAILABLE")
    nt <- d$N_case[good] + d$N_control[good]
    s <- median(d$N_case[good] / nt)
    if (!is.finite(s) || s <= 0 || s >= 1) stop("SOURCE_CASE_FRACTION_INVALID")
    ans$N <- median(nt); ans$s <- s
    list(data = ans, N = ans$N, N_min = min(nt), N_max = max(nt), s = s,
         semantics = paste0(semantics, ";REGIONAL_MEDIAN_OF_SOURCE_COUNTS;VALID_COUNT_ROWS=", sum(good), "/", nrow(d)),
         sdY = "NOT_APPLICABLE_CASE_CONTROL", factor = FALSE)
  }
}

evaluate_pair <- function(a, b, name1, name2, meta, base, qtl1 = FALSE, qtl2 = FALSE) {
  stopifnot(identical(as.character(a$variant), as.character(b$variant)))
  rows <- vector("list", length(P12))
  n <- nrow(a)
  label <- if (grepl("^(MSK|F[2345]$)", name1) || grepl("^(MSK|F[2345]$)", name2))
    "EXPLORATORY_FACTOR_WORKING_SCALE" else "EXPLORATORY_SINGLE_CAUSAL_SCREEN"
  da <- db <- NULL; input_error <- NULL
  if (n >= MIN_COMMON) {
    ds <- tryCatch(list(make_dataset(a, name1, meta, qtl1), make_dataset(b, name2, meta, qtl2)), error = function(e) e)
    if (inherits(ds, "error")) input_error <- conditionMessage(ds) else { da <- ds[[1]]; db <- ds[[2]] }
  }
  for (j in seq_along(P12)) {
    t0 <- proc.time()[["elapsed"]]
    r <- empty_row(base, P12[[j]])
    r$dataset1 <- name1; r$dataset2 <- name2; r$n_common <- n
    r$min_p1 <- finite_min(a$p); r$min_p2 <- finite_min(b$p)
    r$evidence_label <- label
    if (n < MIN_COMMON) {
      r$status <- "INSUFFICIENT_COMMON_SNP"
    } else if (!is.null(input_error)) {
      r$status <- "NOT_ESTIMABLE_INPUT"; r$error_text <- clean_text(input_error)
    } else {
      r$N1 <- da$N; r$N2 <- db$N
      r$N1_min <- da$N_min; r$N1_max <- da$N_max; r$N2_min <- db$N_min; r$N2_max <- db$N_max
      r$case_fraction1 <- da$s; r$case_fraction2 <- db$s
      r$N_semantics1 <- da$semantics; r$N_semantics2 <- db$semantics
      r$sdY1 <- da$sdY; r$sdY2 <- db$sdY
      if (da$factor || db$factor) r$evidence_label <- "EXPLORATORY_FACTOR_WORKING_SCALE"
      warnings <- messages <- character()
      ans <- NULL
      stdout <- capture.output({
        ans <- tryCatch(withCallingHandlers(
          coloc::coloc.abf(da$data, db$data, p1 = 1e-4, p2 = 1e-4, p12 = P12[[j]]),
          warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") },
          message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") }
        ), error = function(e) e)
      })
      r$warning_text <- clean_text(paste(unique(warnings), collapse = " || "))
      r$message_text <- clean_text(paste(unique(messages), collapse = " || "))
      r$package_stdout <- clean_text(paste(stdout, collapse = " | "))
      if (inherits(ans, "error")) {
        r$status <- "COLOC_ERROR"; r$error_text <- clean_text(conditionMessage(ans))
      } else {
        pp <- as.numeric(ans$summary[paste0("PP.H", 0:4, ".abf")])
        for (k in seq_along(pp)) r[[paste0("PP", k - 1L)]] <- pp[[k]]
        r$status <- if (length(pp) == 5L && all(is.finite(pp)) && all(pp >= 0) && abs(sum(pp) - 1) < 1e-6)
          "ESTIMATED_SINGLE_CAUSAL_MODEL" else "ERROR_INVALID_POSTERIOR"
        if (length(pp) == 5L && is.finite(pp[[4]] + pp[[5]]) && pp[[4]] + pp[[5]] > 0)
          r$PP4_given_H3_H4 <- pp[[5]] / (pp[[4]] + pp[[5]])
        if (!is.null(ans$results) && nrow(ans$results) && "SNP.PP.H4" %in% names(ans$results)) {
          jj <- which.max(ans$results$SNP.PP.H4)
          if (length(jj)) {
            r$top_variant <- as.character(ans$results$snp[[jj]])
            r$top_variant_PP_if_H4 <- ans$results$SNP.PP.H4[[jj]]
          }
        }
        if (!is.null(ans$priors)) {
          for (pn in c("p1", "p2", "p12")) {
            if (pn %in% names(ans$priors)) r[[paste0(pn, "_effective")]] <- as.numeric(ans$priors[[pn]])
          }
        }
      }
    }
    r$elapsed_seconds <- proc.time()[["elapsed"]] - t0
    rows[[j]] <- as.data.frame(r, stringsAsFactors = FALSE, optional = TRUE)
  }
  do.call(rbind, rows)
}

main <- function(region_dir) {
  started <- utc(); started_elapsed <- proc.time()[["elapsed"]]
  region_dir <- normalizePath(region_dir, mustWork = TRUE)
  paths <- c(gwas = file.path(region_dir, "gwas.tsv.gz"), qtl = file.path(region_dir, "qtl.tsv.gz"),
             nominations = file.path(region_dir, "nominations.tsv"),
             metadata = file.path(region_dir, "..", "..", "trait_metadata.tsv"))
  if (!all(file.exists(paths))) stop("Required input file missing: ", paste(paths[!file.exists(paths)], collapse = ","))
  identities <- data.frame(input = names(paths), path = normalizePath(paths), md5 = as.character(tools::md5sum(paths)), stringsAsFactors = FALSE)
  identity_path <- file.path(region_dir, "COLOC_INPUT_IDENTITY.tsv")
  complete_path <- file.path(region_dir, "COMPLETE.json")
  result_path <- file.path(region_dir, "RESULTS.tsv")
  if (file.exists(complete_path)) {
    old <- read_tsv(identity_path, c("input", "path", "md5"))
    if (!identical(old$md5, identities$md5) || !file.exists(result_path)) stop("Existing completion has changed/missing inputs or results")
    cat("ALREADY_COMPLETE_IDENTICAL_INPUTS", basename(region_dir), "\n")
    return(invisible(NULL))
  }
  partial <- file.path(region_dir, "RESULTS.partial.tsv")
  if (file.exists(partial) || file.exists(result_path)) stop("Partial/unreceipted output already exists; preserve it for bounded recovery")
  write.table(identities, identity_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  graw <- read_tsv(paths[["gwas"]], c("trait", "variant", "beta", "se", "p", "maf", "N", "N_case", "N_control"))
  qraw <- read_tsv(paths[["qtl"]], c("gene", "variant", "beta", "se", "p", "maf"))
  nominations <- read_tsv(paths[["nominations"]], c("region_id", "layer", "trait1", "trait2", "nomination"))
  meta <- read_tsv(paths[["metadata"]], c("trait", "type", "working_N", "N_semantics"))
  if (!nrow(nominations) || length(unique(nominations$region_id)) != 1L) stop("Expected one region with at least one nomination")
  if (anyDuplicated(meta$trait)) stop("Duplicate trait metadata")
  gprep <- prepare_table(graw, "trait"); qprep <- prepare_table(qraw, "gene")
  gw <- gprep$data; qt <- qprep$data
  raw_g_counts <- table(graw$trait); raw_q_counts <- table(qraw$gene)
  g_index <- split(seq_len(nrow(gw)), gw$trait)
  q_index <- split(seq_len(nrow(qt)), qt$gene)
  # Retain an explicit insufficient-SNP result even if every row for a gene failed QC.
  gene_names <- sort(names(raw_q_counts))
  rm(graw, qraw); invisible(gc())
  nom_key <- paste(nominations$region_id, nominations$layer, nominations$trait1, nominations$trait2, sep = "\r")
  nominations <- do.call(rbind, lapply(split(seq_len(nrow(nominations)), nom_key), function(ii) {
    x <- nominations[ii[[1]], , drop = FALSE]
    x$nomination <- paste(sort(unique(nominations$nomination[ii])), collapse = ";")
    x
  }))
  empty_g <- gw[FALSE, , drop = FALSE]
  empty_q <- qt[FALSE, , drop = FALSE]
  getg <- function(name) { ix <- g_index[[name]]; if (length(ix)) gw[ix, , drop = FALSE] else empty_g }
  get_count <- function(tab, name) if (name %in% names(tab)) as.integer(tab[[name]]) else 0L
  con <- file(partial, "wt"); on.exit(close(con), add = TRUE)
  writeLines(paste(SCHEMA, collapse = "\t"), con)
  rows_written <- 0L; counts <- integer(); nominal_done <- 0L
  emit <- function(rows) {
    stopifnot(identical(names(rows), SCHEMA))
    for (k in names(rows)) if (is.character(rows[[k]])) rows[[k]] <- clean_text(rows[[k]])
    write.table(rows, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE, na = "NA")
    flush(con)
    rows_written <<- rows_written + nrow(rows)
    for (state in rows$status) {
      if (!(state %in% names(counts))) counts[[state]] <<- 0L
      counts[[state]] <<- counts[[state]] + 1L
    }
  }
  for (i in seq_len(nrow(nominations))) {
    nom <- nominations[i, , drop = FALSE]
    t1 <- as.character(nom$trait1[[1]]); t2 <- as.character(nom$trait2[[1]])
    a <- getg(t1); b <- getg(t2)
    base <- list(region_id = as.character(nom$region_id[[1]]), layer = as.character(nom$layer[[1]]),
                 trait1 = t1, trait2 = t2, nomination = as.character(nom$nomination[[1]]),
                 gene = NA_character_, model = "GWAS_GWAS", n1_region = get_count(raw_g_counts, t1),
                 n2_region = get_count(raw_g_counts, t2), n_qtl_gene = NA_integer_,
                 n1_valid = nrow(a), n2_valid = nrow(b), n_qtl_valid = NA_integer_)
    common <- sort(intersect(a$variant, b$variant))
    aa <- a[match(common, a$variant), , drop = FALSE]
    bb <- b[match(common, b$variant), , drop = FALSE]
    emit(evaluate_pair(aa, bb, t1, t2, meta, base))
    if (!length(gene_names)) {
      rr <- empty_row(base); rr$model <- "QTL_SCREEN"; rr$status <- "NO_ELIGIBLE_QTL_GENES"
      rr$n_common <- 0L; emit(as.data.frame(rr, stringsAsFactors = FALSE, optional = TRUE))
    }
    for (gene in gene_names) {
      ix <- q_index[[gene]]
      q <- if (length(ix)) qt[ix, , drop = FALSE] else empty_q
      c3 <- sort(intersect(common, q$variant))
      ag <- aa[match(c3, aa$variant), , drop = FALSE]
      bg <- bb[match(c3, bb$variant), , drop = FALSE]
      qg <- q[match(c3, q$variant), , drop = FALSE]
      genebase <- base; genebase$gene <- gene
      genebase$n_qtl_gene <- get_count(raw_q_counts, gene); genebase$n_qtl_valid <- nrow(q)
      genebase$model <- "GWAS1_QTL"
      genebase$n1_region <- base$n1_region; genebase$n2_region <- genebase$n_qtl_gene
      genebase$n1_valid <- base$n1_valid; genebase$n2_valid <- nrow(q)
      emit(evaluate_pair(ag, qg, t1, paste0("Southam:", gene), meta, genebase, qtl2 = TRUE))
      genebase$model <- "GWAS2_QTL"
      genebase$n1_region <- base$n2_region; genebase$n2_region <- genebase$n_qtl_gene
      genebase$n1_valid <- base$n2_valid; genebase$n2_valid <- nrow(q)
      emit(evaluate_pair(bg, qg, t2, paste0("Southam:", gene), meta, genebase, qtl2 = TRUE))
      genebase$model <- "GWAS1_GWAS2_ON_QTL"
      genebase$n1_region <- base$n1_region; genebase$n2_region <- base$n2_region
      genebase$n1_valid <- base$n1_valid; genebase$n2_valid <- base$n2_valid
      emit(evaluate_pair(ag, bg, t1, t2, meta, genebase))
    }
    nominal_done <- nominal_done + 1L
    write_json(file.path(region_dir, "progress.json"), list(state = "RUNNING", updated_utc = utc(),
      nominations_done = nominal_done, nominations_total = nrow(nominations), result_rows = rows_written,
      status_counts = as.list(counts)))
    cat(utc(), "PAIR_COMPLETE", basename(region_dir), t1, t2, "rows", rows_written, "\n")
  }
  flush(con); close(con); on.exit(NULL, add = FALSE)
  if (!file.rename(partial, result_path)) stop("Final result rename failed")
  receipt <- list(state = "REGION_SCREEN_COMPLETE", started_utc = started, ended_utc = utc(),
    elapsed_seconds = proc.time()[["elapsed"]] - started_elapsed, region_id = as.character(nominations$region_id[[1]]),
    nominations = nrow(nominations), qtl_genes_input = length(gene_names), qtl_genes_eligible = length(q_index), result_rows = rows_written,
    status_counts = as.list(counts), GWAS_QC = gprep[setdiff(names(gprep), "data")],
    QTL_QC = qprep[setdiff(names(qprep), "data")], results_md5 = unname(tools::md5sum(result_path)),
    minimum_common_snps = MIN_COMMON, p1 = 1e-4, p2 = 1e-4, p12 = P12,
    main_p12 = 1e-5, three_way_coloc = "NOT_ESTIMATED", pain_conditioned = FALSE,
    interpretation = "Pairwise exploratory single-causal screens; factor results depend on working-scale N and estimated sdY; not fine mapping, not independent replication, not proof of three-way sharing.",
    window = "Fixed LAVA window; complete-signal-window and multiple-signal review remain necessary",
    coloc_version = as.character(utils::packageVersion("coloc")), R_version = R.version.string)
  write_json(complete_path, receipt)
  cat("COMPLETE", basename(region_dir), rows_written, "\n")
}

selftest <- function() {
  set.seed(20261201)
  n <- 160L
  maf <- runif(n, .05, .45)
  a <- data.frame(trait = "TEST", variant = paste0("1:", seq_len(n), ":A:C"),
    beta = rnorm(n, 0, .004), se = rep(.01, n), p = rep(.5, n), maf = maf,
    N = rep(50000, n), N_case = NA_real_, N_control = NA_real_)
  a$beta[[40]] <- .08; a$p <- 2 * pnorm(-abs(a$beta / a$se))
  q <- a; q$beta <- a$beta * 5; q$se <- .05; q$p <- 2 * pnorm(-abs(q$beta/q$se))
  meta <- data.frame(trait = "TEST", type = "quant", working_N = NA_real_, N_semantics = "SOURCE_N", stringsAsFactors = FALSE)
  base <- list(region_id = "TEST", layer = "TEST", trait1 = "TEST", trait2 = "TEST",
               nomination = "SYNTHETIC", gene = "GENE", model = "SELF_TEST")
  z <- evaluate_pair(a, q, "TEST", "Southam:GENE", meta, base, qtl2 = TRUE)
  stopifnot(all(z$status == "ESTIMATED_SINGLE_CAUSAL_MODEL"), identical(names(z), SCHEMA), nrow(z) == 3L)
  dd1 <- make_dataset(a, "TEST", meta)$data; dd2 <- make_dataset(q, "Southam:GENE", meta, TRUE)$data
  delta <- numeric(3)
  for (j in seq_along(P12)) {
    invisible(capture.output(direct <- suppressWarnings(coloc::coloc.abf(dd1, dd2, p1=1e-4, p2=1e-4, p12=P12[[j]]))))
    delta[[j]] <- max(abs(unlist(z[j, paste0("PP", 0:4)]) - as.numeric(direct$summary[paste0("PP.H", 0:4, ".abf")])))
  }
  stopifnot(max(delta) < 1e-12)
  small <- evaluate_pair(a[1:99,], q[1:99,], "TEST", "Southam:GENE", meta, base, qtl2=TRUE)
  stopifnot(all(small$status == "INSUFFICIENT_COMMON_SNP"))
  dup <- prepare_table(rbind(a, a[1,]), "trait")
  stopifnot(dup$duplicate_rows_excluded == 2L, nrow(dup$data) == n-1L)
  meta_cc <- data.frame(trait = "TEST", type = "cc", working_N = NA_real_, N_semantics = "SOURCE_CASE_CONTROL", stringsAsFactors=FALSE)
  bad <- evaluate_pair(a,q,"TEST","Southam:GENE",meta_cc,base,qtl2=TRUE)
  stopifnot(all(bad$status=="NOT_ESTIMABLE_INPUT"),identical(names(bad),SCHEMA))
  cc <- a; cc$N_case <- 10000; cc$N_control <- 40000
  goodcc <- evaluate_pair(cc,q,"TEST","Southam:GENE",meta_cc,base,qtl2=TRUE)
  stopifnot(all(goodcc$status=="ESTIMATED_SINGLE_CAUSAL_MODEL"),all(goodcc$case_fraction1==.2))
  stopifnot(all(z$three_way_coloc=="NOT_ESTIMATED"), all(!z$pain_conditioned))
  # Exercise the complete I/O path, including incremental writes, mixed model rows,
  # original side-specific counts, completion identity and idempotent re-entry.
  fixture <- tempfile("coloc_selftest_"); rd <- file.path(fixture,"regions","TEST")
  dir.create(rd,recursive=TRUE)
  on.exit(unlink(fixture,recursive=TRUE),add=TRUE)
  a2 <- a; a2$trait <- "TEST2"
  gm <- rbind(a,a[1,],a2)
  qm <- data.frame(gene="GENE",q[,c("variant","beta","se","p","maf")],stringsAsFactors=FALSE)
  gz <- gzfile(file.path(rd,"gwas.tsv.gz"),"wt")
  write.table(gm,gz,sep="\t",row.names=FALSE,quote=FALSE,na="NA"); close(gz)
  gz <- gzfile(file.path(rd,"qtl.tsv.gz"),"wt")
  write.table(qm,gz,sep="\t",row.names=FALSE,quote=FALSE,na="NA"); close(gz)
  nom <- data.frame(region_id="TEST",layer="SELF_TEST",trait1="TEST",trait2="TEST2",nomination="SYNTHETIC")
  mt <- rbind(meta,transform(meta,trait="TEST2"))
  write.table(nom,file.path(rd,"nominations.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  write.table(mt,file.path(fixture,"trait_metadata.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
  main(rd)
  disk <- read_tsv(file.path(rd,"RESULTS.tsv"),SCHEMA)
  stopifnot(nrow(disk)==12L,all(disk$n_common==159L),file.exists(file.path(rd,"COMPLETE.json")))
  dq <- disk[disk$model=="GWAS1_QTL",]
  stopifnot(all(dq$n1_region==161L),all(dq$n2_region==160L),all(dq$n1_valid==159L),all(dq$n2_valid==160L))
  main(rd)
  out <- list(state="PASS", tests=c("official_coloc_agreement_all_three_priors","fixed_output_schema",
    "insufficient_common_variants","exclude_all_duplicate_key_rows","missing_case_fraction_is_local_failure",
    "case_control_success","interpretation_labels","regional_incremental_io","side_specific_snp_counts",
    "identical_input_completion_is_idempotent"), maximum_PP_difference=max(delta),
    coloc_version=as.character(utils::packageVersion("coloc")), R_version=R.version.string)
  cat(json(out),"\n")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript g2_coloc_region.R REGION_DIR | --self-test")
if (args[[1]] == "--self-test") {
  selftest()
} else {
  tryCatch(main(args[[1]]), error = function(e) {
    target <- file.path(args[[1]], "ERROR.json")
    if (dir.exists(args[[1]])) try(write_json(target,list(state="REGION_PROCESS_ERROR",utc=utc(),error=conditionMessage(e))),silent=TRUE)
    message("REGION_PROCESS_ERROR: ",conditionMessage(e)); quit(status=2L)
  })
}

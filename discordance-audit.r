read_fasta_base <- function(fasta_path) {
  lines <- trimws(readLines(fasta_path, warn = FALSE))
  lines <- lines[nzchar(lines)]
  headers <- grep("^>", lines)
  if (length(headers) == 0) stop("No FASTA headers found in: ", fasta_path)

  records <- list()
  for (i in seq_along(headers)) {
    s_line <- headers[i] + 1L
    e_line <- if (i < length(headers)) headers[i + 1L] - 1L else length(lines)
    rec_id <- strsplit(sub("^>\\s*", "", lines[headers[i]]), "\\s+")[[1]][1]
    seq_str <- if (s_line <= e_line) toupper(gsub("\\s+", "", paste(lines[s_line:e_line], collapse = ""))) else ""
    records[[rec_id]] <- strsplit(seq_str, "", fixed = TRUE)[[1]]
  }
  records
}

# Policy A (strict): exclude any window with n_prop > max_n_prop; count SNV only on A/C/G/T
# Policy B (lenient): compute GC on all non-N; treat N mismatches as potential SNV if count_n_as_snv = TRUE
score_windows_policy <- function(seq_vec, ref_vec, win_size = 100L, step = 50L,
                                 policy = c("strict", "lenient"), max_n_prop = 0.2) {
  policy <- match.arg(policy)
  seq_vec <- toupper(as.character(seq_vec))
  ref_vec <- toupper(as.character(ref_vec))
  if (length(seq_vec) != length(ref_vec)) stop("Sequence lengths must match.")

  n <- length(seq_vec)
  starts <- if (n < win_size) 1L else seq.int(1L, n - win_size + 1L, by = step)
  canonical <- c("A", "C", "G", "T")

  rows <- lapply(starts, function(s) {
    e <- min(n, s + win_size - 1L)
    q <- seq_vec[s:e]
    r <- ref_vec[s:e]
    n_prop <- sum(q == "N") / length(q)

    if (policy == "strict") {
      valid_gc <- q %in% canonical
      gc_pct <- if (n_prop > max_n_prop || sum(valid_gc) == 0L) NA_real_ else round(100 * sum(q[valid_gc] %in% c("G", "C")) / sum(valid_gc), 2)
      valid_snv <- (q %in% canonical) & (r %in% canonical)
      snv_count <- as.integer(sum(q[valid_snv] != r[valid_snv]))
      high_risk <- !is.na(gc_pct) && (snv_count >= 3L || gc_pct < 35 || gc_pct > 70)
    } else {
      valid_gc <- q != "N"
      gc_pct <- if (sum(valid_gc) == 0L) NA_real_ else round(100 * sum(q[valid_gc] %in% c("G", "C")) / sum(valid_gc), 2)
      snv_count <- as.integer(sum(q != r))
      high_risk <- !is.na(gc_pct) && (snv_count >= 3L || gc_pct < 35 || gc_pct > 70)
    }

    data.frame(
      start = as.integer(s), end = as.integer(e),
      n_prop = round(n_prop, 4), gc_pct = gc_pct,
      snv_count = snv_count, high_risk = high_risk,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

audit_discordance <- function(seq_vec, ref_vec, win_size = 100L, step = 50L, max_n_prop = 0.2) {
  a <- score_windows_policy(seq_vec, ref_vec, win_size, step, "strict", max_n_prop)
  b <- score_windows_policy(seq_vec, ref_vec, win_size, step, "lenient", max_n_prop)

  ledger <- data.frame(
    start = a$start,
    end = a$end,
    n_prop = a$n_prop,
    gc_strict = a$gc_pct,
    gc_lenient = b$gc_pct,
    gc_delta = round(abs(a$gc_pct - b$gc_pct), 2),
    snv_strict = a$snv_count,
    snv_lenient = b$snv_count,
    snv_delta = abs(b$snv_count - a$snv_count),
    risk_strict = a$high_risk,
    risk_lenient = b$high_risk,
    discordant = (a$high_risk != b$high_risk) | (a$snv_count != b$snv_count) | is.na(a$gc_pct) != is.na(b$gc_pct),
    stringsAsFactors = FALSE
  )

  ledger$priority <- ifelse(
    ledger$risk_strict != ledger$risk_lenient, "RE_SEQ_TRIAGE",
    ifelse(ledger$discordant, "MONITOR_N_SHIFT", "AGREE")
  )

  ledger[order(-as.integer(ledger$priority == "RE_SEQ_TRIAGE"), -ledger$snv_delta, -ledger$gc_delta, ledger$start), ]
}
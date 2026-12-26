source("discordance-audit.r")

set.seed(7)
ref_seq <- sample(c("A", "C", "G", "T"), 300, replace = TRUE)
qry_seq <- ref_seq
qry_seq[c(12, 15, 19)] <- c("A", "T", "G")   # SNV cluster
qry_seq[210:245] <- "N"                    # Ambiguous/low-coverage block

ledger <- audit_discordance(qry_seq, ref_seq, win_size = 100L, step = 100L, max_n_prop = 0.2)
print(ledger)

summary_tbl <- data.frame(
  total_windows = nrow(ledger),
  re_seq_triage = sum(ledger$priority == "RE_SEQ_TRIAGE"),
  monitor_n_shift = sum(ledger$priority == "MONITOR_N_SHIFT"),
  agree = sum(ledger$priority == "AGREE"),
  agreement_rate = round(mean(!ledger$discordant), 4)
)
print(summary_tbl)

dir.create("outputs", showWarnings = FALSE)
write.csv(ledger, "outputs/discordance_ledger.csv", row.names = FALSE)
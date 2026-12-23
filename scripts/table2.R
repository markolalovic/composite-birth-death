# scripts/table2.R
#
# Table 2. Empirical survival probabilities, with the total number
# of simulated trajectories in parentheses.
#
# Requires only base R (4.0 or later). Run from the repository root in order.
#   Rscript scripts/precompute_surviving_stats.R
#   Rscript scripts/boundary_test_MLE_parallel.R
#   Rscript scripts/table2.R
#
# Input:  data/wald_summary_T1000_M100.csv for the pilot
#         data/wald_summary_T1000_M1000.csv for the full experiment
# Output: tables/table2.tex
# 

T_max <- 1000L
M <- 1000L

infile <- sprintf("data/wald_summary_T%d_M%d.csv", T_max, M)
tab <- read.csv(infile)
tab <- tab[order(tab$b1, tab$b2), ]

b1 <- unique(tab$b1)
b2 <- unique(tab$b2)
stopifnot(length(b1) == 4L, length(b2) == 5L, b2[1] == 0,
          all(tab$M == M), all(table(tab$b1, tab$b2) == 1L))

# Earlier summaries stored survival_hat = M / n_simulated.
# Recover the counts from the full-precision CSV if needed.
if (!"n_simulated" %in% names(tab)) {
  tab$n_simulated <- round(tab$M / tab$survival_hat)
}

tab$survival <- tab$M / tab$n_simulated

tex_row <- function(label, cells) {
  paste0("  ", paste(c(label, cells), collapse = " & "), " \\\\")
}

header <- tex_row("", sprintf("\\bTwoCol{%g}", b2))

rows <- vapply(b1, function(x) {
  d <- tab[tab$b1 == x, ]
  cells <- sprintf("$%.3f\\,(%d)$", d$survival, d$n_simulated)
  tex_row(sprintf("$b_1=%.3f$", x), cells)
}, character(1))

# Write the complete LaTeX table.
tex <- c(
  sprintf("%% table2.tex"),
  sprintf(r"(\begin{table}[tbp]
\centering
\caption{Empirical survival probabilities $M/L$ for the parameter values
in Table~\ref{tab:wald}. For each pair, $L$ (in parentheses) is the
total number of trajectories simulated until $M=%d$ survived to $T=%d$.}
\label{tab:survival}
\smallskip
\renewcommand{\arraystretch}{1.15}
\newcommand{\bTwoCol}[1]{\makebox[0.14\linewidth]{$b_2=#1$}}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lccccc@{}}
  \hline)", M, T_max),
  header,
  "  \\hline",
  rows,
  r"(  \hline
\end{tabular*}
\end{table})"
)

dir.create("tables", showWarnings = FALSE)
writeLines(tex, "tables/table2.tex")
cat("Saved tables/table2.tex\n")

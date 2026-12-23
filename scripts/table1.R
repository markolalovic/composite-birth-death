# scripts/table1.R
#
# Table 1. Estimated Type I error probability and power of the one-sided
# Wald test for triadic transmission, with Monte Carlo standard errors.
#
# Requires only base R (4.0 or later). Run from the repository root in order.
#   Rscript scripts/precompute_surviving_stats.R
#   Rscript scripts/boundary_test_MLE_parallel.R
#   Rscript scripts/table1.R
#
# Input:  data/wald_summary_T1000_M100.csv for the pilot
#         data/wald_summary_T1000_M1000.csv for the full experiment
# Output: tables/table1.tex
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

# Format each estimate followed by its Monte Carlo standard error.
digits <- if (M == 100L) 2L else 3L

tex_row <- function(label, cells) {
  paste0("  ", paste(c(label, cells), collapse = " & "), " \\\\")
}

header <- tex_row("", sprintf("\\bTwoCol{%g}", b2))

rows <- vapply(b1, function(x) {
  d <- tab[tab$b1 == x, ]
  cells <- sprintf("$%.*f\\,(%.3f)$", digits, d$rate, d$mcse)
  tex_row(sprintf("$b_1=%.3f$", x), cells)
}, character(1))

# Write the complete LaTeX table.
tex <- c(
  sprintf("%% table1.tex"),
  r"(\begin{table}[tbp]
\centering
\caption{One-sided Wald test for triadic transmission at nominal level
$0.05$. The first numerical column ($b_2=0$) gives the estimated
Type~I error probability. The remaining columns ($b_2>0$) give the
estimated power.}
\label{tab:wald}
\smallskip
\renewcommand{\arraystretch}{1.15}
\newcommand{\bTwoCol}[1]{\makebox[0.14\linewidth]{$b_2=#1$}}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lccccc@{}}
  \hline)",
  header,
  "  \\hline",
  rows,
  sprintf(r"(  \hline
\end{tabular*}
\par\smallskip
\begin{minipage}{\linewidth}
\small\raggedright
For each pair of true values $b_1=N\beta_1$ and $b_2=N^2\beta_2$,
we used $M=%d$ independent unmarked trajectories of the simplicial SIS
model conditioned on survival to $T=%d$ ($N=100$, $X_0=10$, $\mu=1$).
Monte Carlo standard errors are in parentheses.
\end{minipage}
\end{table})", M, T_max)
)

dir.create("tables", showWarnings = FALSE)
writeLines(tex, "tables/table1.tex")
cat("Saved tables/table1.tex\n")

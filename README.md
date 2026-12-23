# composite-birth-death

Code for likelihood-based inference in finite-state birth-death processes with composite birth mechanisms.

The general problem is a continuous-time Markov population process with an absorbing state and additive birth rates,

$$
\lambda_k(\beta)=\sum_{i=1}^K \beta_i f_i(k),
$$

where each observed upward jump is produced by one of several latent mechanisms. When birth events are unmarked, inference must separate the mechanism-specific rates from a single aggregate trajectory. When observations are conditioned on non-extinction, inference must also correct the survival-selection bias caused by the absorbing state.

Resources:

- [Documentation of functions and reproducibility workflow](https://markolalovic.github.io/composite-birth-death/)
- [arXiv](https://arxiv.org/abs/2604.20422)
- [Slides](https://zenodo.org/records/20689342)

## Background

We consider likelihood-based inference for continuous-time birth-death processes, or Markov population processes, with composite birth rates. Several distinct mechanisms contribute additively to the total birth intensity. When events are unmarked, the observed path records an upward jump but not which mechanism produced it. Estimating the individual mechanism intensities from a single aggregate trajectory is therefore a deconvolution problem in event space: the state is one-dimensional, but its upward increments arise from a mixture of latent event types.

The second issue is survival conditioning. For inference from trajectories conditioned on survival up to time $T$, we use the $Q$-process obtained by the Doob $h$-transform. For finite $T$, its law differs from that of the original process conditioned on survival up to $T$.

The code simulates trajectories using the Gillespie algorithm, extracts sufficient statistics and computes the unconditional MLE and the $Q$-process MLE. For the simplicial SIS model with pairwise and triadic transmission, we implement a one-sided Wald test for the presence of the triadic mechanism. The test uses the Fisher information evaluated at the $Q$-process MLE.

Beyond epidemic processes, similar issues of latent event types and survival conditioning can arise in population and extinction biology, chemical reaction networks, and models of social or information diffusion.


## How to

Run the following commands from the repository root.

### Reproduce Figures 3–7 and Tables 1 and 2

The analysis requires R and the `dplyr` package. The parallel scripts use `mclapply` on macOS or Linux.

```bash
./reproduce_figures.sh
Rscript scripts/table1.R
Rscript scripts/table2.R
```

The shell script reuses existing files in `data/simulated/`, generates Figures 3–7 in `figures/` and writes the Wald test results for 20 parameter pairs to `data/wald_summary_T1000_M1000.csv`.

The last two commands generate the LaTeX tables from this summary.

- `tables/table1.tex` — estimated Type I error probabilities and power, with Monte Carlo standard errors.
- `tables/table2.tex` — empirical survival probabilities and the total numbers of simulated trajectories.


## Citation

If you find this useful in your work, please cite the corresponding [paper](https://arxiv.org/abs/2604.20422):

```bibtex
@misc{lalovic2026birthdeathprocesses,
      title={Likelihood-based inference for birth-death processes with composite birth mechanisms}, 
      author={Marko Lalovic and Nicos Georgiou and Istvan Z. Kiss},
      year={2026},
      eprint={2604.20422},
      archivePrefix={arXiv},
      primaryClass={math.ST},
      url={https://arxiv.org/abs/2604.20422}, 
}
```

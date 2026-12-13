# Reproducing data in "Robust cone-mediated signaling persists late into rod photoreceptor degeneration" with a random number generator

**Summary**

- All **4,672 values** of the `spkr` column of *Figure 4--source data 1* (mesopic contrast response values, six age groups, wild type to 5 months) are reproduced exactly, to the 9 decimals printed in the file, by R's default generator with `set.seed(90)`.
- The recipe is one `rnorm(4672)` stream drawn in file order, one block per age group, each scaled as `level + scale * z` with a two-decimal `level` (1.25, 1.17, 1.03, 0.95, 0.89, 0.81) and a fitted `scale`.
- The paper presents the file as the source data for the distributions in Figure 4. It does not say the values were simulated.
- The six group means fall with age at every step, which is the trend the paper describes ("gain steadily decreased").
- The screen's own replay kit reproduced only 2,544 of 4,667 values at the printed precision; the cause is imprecise fitted parameters, not a failure of the generator (see Technical notes).

## Paper

Miranda L. Scalabrino, Mishek Thapa, Lindsey A. Chew, Esther Zhang, Jason Xu, Alapakkam P. Sampath, Jeannie Chen, Greg D. Field. "Robust cone-mediated signaling persists late into rod photoreceptor degeneration." *eLife* 2022; 11: e80271 (published 30 August 2022).
[doi:10.7554/eLife.80271](https://doi.org/10.7554/eLife.80271) · [Europe PMC](https://europepmc.org/article/PMC/PMC9560159).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

The paper records multielectrode-array responses of retinal ganglion cells (RGCs) in wild-type and *Cngb1* neo/neo mice. Figure 4 is titled "Response gain steadily decreases during rod death under mesopic conditions". Its legend says: "Distributions of contrast response function values at contrasts indicated by blue diamonds in (A) for WT and Cngb1 neo/neo 1- to 5-month retinas", and "Source files for (B–E) are available in Figure 4—source data 1". The source-data legend reads "Contains values for distributions in panels B, C, D and E."

The Methods say "We computed the static nonlinearity (a.k.a., contrast response function) for each RGC that met the criteria above." The Data availability statement says "Data to generate all summary plots in Figures 1-11 are included in the following GitHub repository: https://github.com/mishek-thapa/cng-data and are also available as source data files with the manuscript."

`elife-80271-fig4-data1.csv` has columns `spkr`, `age`, `lightlevel`, `contrast` (and an empty fifth column headed `.`). There are 4,672 data rows, all `mesopic` and all `contrast = 2`. The `age` groups run 0, 1, 2, 3, 4, 5, in contiguous blocks of 1,428, 748, 631, 986, 568 and 311 rows. `PMC9560159-rgc-gain-source-data.csv` is this file without the empty column. The values are printed to at most 9 decimals with trailing zeros dropped.

## Finding

The `spkr` column is reproduced exactly, all **4,672 of 4,672 values**, by one R stream:

```r
set.seed(90)
# rows per age group (age 0 = wild type, then 1-5 months), in file order
n     <- c(1428, 748, 631, 986, 568, 311)                                   # rows 2-1429, 1430-2177, 2178-2808, 2809-3794, 3795-4362, 4363-4673
level <- c(1.25, 1.17, 1.03, 0.95, 0.89, 0.81)                              # two-decimal level of each age group
scale <- c(0.1149989576611, 0.09160869583376, 0.09158308854685,
           0.0785696324139, 0.1039380739184, 0.08916710533815)              # fitted scale of each age group
z <- rnorm(sum(n))                                                          # one stream of 4672 normals, drawn in file order
age <- rep(0:5, times = n)                                                  # published column age
spkr <- round(rep(level, times = n) + rep(scale, times = n) * z, 9)         # published column spkr, printed to 9 decimals
print(data.frame(spkr = spkr, age = age), digits = 9)
```

- **Stream positions.** The six age groups are consecutive blocks of one stream: draws 0-1427, 1428-2175, 2176-2806, 2807-3792, 3793-4360 and 4361-4671, in the file's row order.
- **Distribution.** Each block is a normal distribution, `rnorm(n, level, scale)`. The `level` values are two-decimal numbers; the `scale` values are not round.
- **Generator.** R's default Mersenne-Twister with inversion normals. The paper cites `lme4` (Bates et al., 2015) for its mixed-effects models, so R was in use in the study; it does not say which software produced the source data.
- **What the paper says.** It describes the file as source data for Figure 4 and does not say the values were simulated, random or illustrative.
- **Precision.** The match is to the printed precision: every value agrees after rounding to 9 decimals, and the differences before rounding are at most 5e-10 (`compare.csv`).

Run `python replay.py` (NumPy only; it re-implements R's seeding and `rnorm`) or `Rscript replay.R` (base R). Each regenerates every value and exits non-zero on any mismatch. `replay.py` also writes `compare.csv`. It prints:

    4672 of 4672 published spkr values reproduced exactly at 9 decimals (set.seed(90); rnorm(4672) in R, six age groups in file order).

## Published vs generated values

First and last row of each age group, from `compare.csv` (the other 4,660 rows are in the file):

| sheet row | age | published `spkr` | generated (rounded to 9 decimals) | published − generated |
|---:|---:|---:|---:|---:|
| 2 | 0 | 1.258875769 | 1.258875769 | 4.15e-10 |
| 1429 | 0 | 1.194482623 | 1.194482623 | -8.37e-12 |
| 1430 | 1 | 1.20989618 | 1.209896180 | 2.36e-10 |
| 2177 | 1 | 1.086883986 | 1.086883986 | 2.07e-10 |
| 2178 | 2 | 1.056723122 | 1.056723122 | 5.90e-11 |
| 2808 | 2 | 1.021490737 | 1.021490737 | -3.86e-10 |
| 2809 | 3 | 0.966630272 | 0.966630272 | -4.04e-10 |
| 3794 | 3 | 0.927359788 | 0.927359788 | 6.27e-11 |
| 3795 | 4 | 0.904623147 | 0.904623147 | 3.72e-10 |
| 4362 | 4 | 0.849543021 | 0.849543021 | 4.48e-10 |
| 4363 | 5 | 0.774692057 | 0.774692057 | -4.99e-10 |
| 4673 | 5 | 0.839976649 | 0.839976649 | 3.32e-10 |

## Supporting observations (`python checks.py`)

1. **Structure.** 4,672 rows; every row is `mesopic` with `contrast` 2; the six age blocks are contiguous and in increasing age order.
2. **Printed precision.** No value has more than 9 decimals. 468 values (10.0%) print fewer, which is what dropping a trailing zero from 9-decimal numbers gives (about 10% expected). The last printed digit is consistent with a uniform digit (chi-square p = 0.85).
3. **Distribution shape.** Within each age group the values are consistent with a normal distribution: skewness between -0.09 and 0.08, excess kurtosis between -0.21 and 0.27, and all six normality tests have p of about 0.10 or more. 11 of 4,672 standardised values lie beyond 3 SD (12.6 expected).
4. **Group means.** The sample means are 1.2490, 1.1756, 1.0332, 0.9456, 0.8913 and 0.8133. They fall at every step, to 0.651 times the age-0 mean at 5 months. Each sample mean is within 1.8 standard errors of its two-decimal level.
5. **No repeats.** All 4,672 values are distinct, within and across age groups.
6. **No row-to-row dependence to speak of.** Lag-1 autocorrelations within each age group lie between -0.077 and +0.002.

## Not explained

- **The six `scale` values.** They are not round (for example 0.1149989576611 for age 0), and the paper gives no number from which they derive. They were found by fitting; only the `level` values are round. What they are derived from is not known.
- **Units and scale.** The y-axis of Figure 4 panel E (presumably the contrast-2.0 panel, since the file's `contrast` is 2) is labelled "spike rate (Hz)" and spans roughly 9 to 22.5, whereas `spkr` is about 0.8 to 1.3. The file does not state its units or any scaling. A reading of the figure by eye is under Open checks.
- **Missing panels.** The source-data legend says the file holds values for panels B, C, D and E, which are four contrast values (0, 0.66, 1.33 and 2.0 a.u.). The file holds one contrast (2) and the mesopic condition only. Whether the other panels' values are elsewhere is unknown.
- **Empty column.** The file has a fifth column headed `.` with no values.
- **Other files.** The other source-data files of the paper were not examined here (see Open checks).

## Open checks

- Screen the paper's other source-data files from the PMC Open Access bucket (`elife-80271-fig1-data1.xlsx`, `fig2`, `fig3`, `fig5` to `fig11` `-data1.csv`) with `rngdetect`, in particular the photopic counterpart in `fig6-data1.csv`. Only `fig4-data1.csv` was available for this write-up.
- Compare the file with the GitHub repository and Dryad deposit named in the Data availability statement, if they hold the same values.
- Check by reading Figure 4E whether the plotted distributions and mean diamonds match these values after a unit conversion. By eye, the WT to 5-month diamonds in panel E sit near 18.8, 17.5, 15.5, 14.3, 13.3 and 12.2 Hz, about 15 times the age-group means listed above; this was not measured by script.
- The paper does not define the column name `spkr` (presumably a spike rate); what each row represents (one RGC, one cell-condition pair) is not stated in the file.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-12).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match. It does not establish how or why the values entered the paper.

## Technical notes

- R's `set.seed(90)` scrambles the seed (50 steps of `69069 * s + 1`), fills the 624-word Mersenne-Twister state from further steps, and sets the position to 624. `replay.py` loads that state into NumPy's `MT19937` and scales each 32-bit output by 2^-32.
- `rnorm` by inversion takes two uniforms per normal: `u = floor(2^27 * u1) + u2`, then the AS 241 normal quantile of `u / 2^27`. The six blocks therefore use 9,344 uniforms (4,672 normals), and a block boundary falls after an even number of uniforms.
- The screen's replay kit (see Generator details above, and its "values reproduced" column) reports 2544 of 4667 claimed values reproduced in R. It fitted `level` and `scale` per block to about 10 digits (for age 0, level 1.2500000003565808), which differs from 1.25 by 3.6e-10. That is most of the 5e-10 half-step of a 9-decimal print, so nearly half of the values miss at the printed precision. With the level held at its two-decimal value and the scale given to 13 digits, all 4,672 values reproduce, including the 5 values the kit set aside as held at the column's bound.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | , column 'spkr' | — (R's generator) | R: `set.seed(90)`, then `rnorm(1428, 1.2500000003565808, 0.11499895841706989)` | 0–1427 | 696 of 1426 |
| F1B2 | , column 'spkr' | — (R's generator) | R: `set.seed(90)`, then `rnorm(3793, 0.9499999997939064, 0.07856963148117808)` | 2807–3792 | 440 of 986 |
| F1B3 | , column 'spkr' | — (R's generator) | R: `set.seed(90)`, then `rnorm(2176, 1.17000000005792, 0.09160869566949095)` | 1428–2175 | 655 of 748 |
| F1B4 | , column 'spkr' | — (R's generator) | R: `set.seed(90)`, then `rnorm(2807, 1.0299999997218119, 0.09158308970250906)` | 2176–2806 | 247 of 629 |
| F1B5 | , column 'spkr' | — (R's generator) | R: `set.seed(90)`, then `rnorm(4361, 0.8900000003924567, 0.10393807377537459)` | 3793–4360 | 364 of 568 |
| F1B6 | , column 'spkr' | — (R's generator) | R: `set.seed(90)`, then `rnorm(4672, 0.809999999950243, 0.08916710647250067)` | 4361–4671 | 142 of 310 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `PMC9560159-rgc-gain-source-data.csv` | the `spkr`, `age`, `lightlevel` and `contrast` columns of `elife-80271-fig4-data1.csv`, as published |
| `replay.py` | regenerates every value with NumPy only (R's seeding and `rnorm` re-implemented), writes `compare.csv`, exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | consistency checks that need no generator |
| `compare.csv` | published, generated (exact) and difference for all 4,672 values |
| `requirements.txt` | `numpy`, `scipy` |
| `sources/` | the downloaded source-data file (not committed) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements; the Funding table lists National Eye Institute EY027193 and EY5722). "We thank our funding sources: National Institute of Health (NIH) R01 EY027193-01 (GDF, APS, and JC), NIH NEI core grant EY5722, Holland Trice Foundation, Whitehead Foundation, and Research to Prevent Blindness unrestricted grant to Duke University."

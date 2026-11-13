# Regenerate the 'spkr' column of Figure 4--source data 1 (PMC9560159) in base R.
#
# Paper: "Robust cone-mediated signaling persists late into rod photoreceptor degeneration",
# eLife 2022; 11:e80271. https://doi.org/10.7554/eLife.80271
#
# The paper's analysis used R (lme4 linear mixed-effects models), and R's default generator
# (Mersenne-Twister, Inversion normals) reproduces the file directly:
#   set.seed(90); z <- rnorm(4672)               one stream, drawn in file order
#   spkr <- round(level[age] + scale[age] * z, 9)   per age group
# `replay.py` does the same in NumPy by re-implementing R's seeding and rnorm().
#
# Run:  Rscript replay.R     (base R only; exits non-zero if any value fails to reproduce)

d <- read.csv("PMC9560159-rgc-gain-source-data.csv", colClasses = "character")

seed <- 90
decimals <- 9
# age -> level (round two-decimal number) and scale (centre of the interval of values that
# reproduce every printed digit of the age group)
level <- c("0" = 1.25, "1" = 1.17, "2" = 1.03, "3" = 0.95, "4" = 0.89, "5" = 0.81)
scale <- c("0" = 0.1149989576611, "1" = 0.09160869583376, "2" = 0.09158308854685,
           "3" = 0.0785696324139, "4" = 0.1039380739184, "5" = 0.08916710533815)

set.seed(seed)
z <- rnorm(nrow(d))
gen <- level[d$age] + scale[d$age] * z
ok <- round(gen * 10^decimals) == round(as.numeric(d$spkr) * 10^decimals)

for (a in names(level)) {
  i <- d$age == a
  cat(sprintf("age %s: %d of %d values reproduced; level %s, scale %s\n", a, sum(ok[i]), sum(i),
              level[[a]], scale[[a]]))
}
cat(sprintf("\n%d of %d published spkr values reproduced exactly at %d decimals (set.seed(%d); rnorm(%d), six age groups in file order).\n",
            sum(ok), length(ok), decimals, seed, nrow(d)))
if (!all(ok)) quit(status = 1)

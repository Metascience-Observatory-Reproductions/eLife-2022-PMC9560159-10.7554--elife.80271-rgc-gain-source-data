"""Regenerate the 'spkr' column of Figure 4--source data 1 (PMC9560159) from R's set.seed(90); rnorm().

Paper: "Robust cone-mediated signaling persists late into rod photoreceptor degeneration",
eLife 2022; 11:e80271. https://doi.org/10.7554/eLife.80271

The source-data file elife-80271-fig4-data1.csv (transcribed in PMC9560159-rgc-gain-source-data.csv)
has 4,672 values of `spkr` in six consecutive age groups (age 0 = wild type, then 1-5 months). This
script regenerates all of them as R's default generator would:

    set.seed(90); z <- rnorm(4672)             # one stream, drawn in file order
    spkr <- round(level[age] + scale[age] * z, 9)   # per age group; printed to 9 decimals

`level` is a round two-decimal number per age group; `scale` is a fitted number (see README).

R's default generator is a Mersenne Twister seeded by a scrambling of the seed, and rnorm() uses
"inversion": two uniforms per normal, passed through the AS 241 normal quantile function. Both are
re-implemented below with NumPy only (checked against R itself to 2e-16), so Python needs no R.
`replay.R` does the same in base R.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NAME = "eLife-2022-PMC9560159-10.7554--elife.80271-rgc-gain-source-data"

# --- the generating recipe -----------------------------------------------------------------
SEED = 90
# age -> (level, scale). Levels are two-decimal numbers; scales are the centre of the interval of
# values that reproduce every printed digit of that age group (13 significant digits).
PARAMS = {
    0: (1.25, 0.1149989576611),
    1: (1.17, 0.09160869583376),
    2: (1.03, 0.09158308854685),
    3: (0.95, 0.0785696324139),
    4: (0.89, 0.1039380739184),
    5: (0.81, 0.08916710533815),
}
DECIMALS = 9      # the file prints 9 decimals (trailing zeros dropped)


# --- R's set.seed(seed) and rnorm(n), in NumPy ---------------------------------------------
def r_uniforms(seed, n):
    """runif(n) after set.seed(seed) under R's defaults (Mersenne-Twister)."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):                      # R's initial scrambling of the seed
        s = (69069 * s + 1) & 0xFFFFFFFF
    iseed = []
    for _ in range(625):                     # dummy[0] (the position) + 624 state words
        s = (69069 * s + 1) & 0xFFFFFFFF
        iseed.append(s)
    key = np.array(iseed[1:], dtype=np.uint32)
    bg = np.random.MT19937()
    bg.state = {"bit_generator": "MT19937", "state": {"key": key, "pos": 624}}  # R sets position 624
    u = bg.random_raw(n).astype(np.float64) * 2.3283064365386963e-10   # 2^-32
    lo = 0.5 * 2.328306437080797e-10                                   # R's fixup(): keep in (0, 1)
    return np.clip(u, lo, 1 - lo)


def qnorm(p):
    """Wichura's AS 241 (PPND16), as used by R's qnorm(p), for p in (1e-11, 1 - 1e-11)."""
    p = np.asarray(p, dtype=float)
    q = p - 0.5
    out = np.empty_like(p)
    m = np.abs(q) <= 0.425
    r = 0.180625 - q[m] * q[m]
    out[m] = q[m] * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                          + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                      + 133.14166789178437745) * r + 3.387132872796366608) / (
        ((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
            + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
          + 42.313330701600911252) * r + 1.0)
    tail = ~m
    r = np.where(q[tail] < 0, p[tail], 1 - p[tail])
    r = np.sqrt(-np.log(r)) - 1.6
    v = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r
             + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r
          + 4.6303378461565452959) * r + 1.42343711074968357734) / (
        ((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r
            + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r
          + 2.05319162663775882187) * r + 1.0)
    out[tail] = np.where(q[tail] < 0, -v, v)
    return out


def r_rnorm(seed, n):
    """set.seed(seed); rnorm(n) in R (inversion: two uniforms per normal, BIG = 2^27)."""
    u = r_uniforms(seed, 2 * n)
    big = 134217728.0
    return qnorm((np.floor(big * u[0::2]) + u[1::2]) / big)


# --- compare with the published values -----------------------------------------------------
with open(HERE / f"{NAME}.csv", encoding="utf-8", newline="") as f:
    rows = list(csv.DictReader(f))
n_rows = len(rows)
z = r_rnorm(SEED, n_rows)

out, tally = [], {}
for i, r in enumerate(rows):
    level, scale = PARAMS[int(r["age"])]
    g = level + scale * z[i]                                  # exact generator output, unrounded
    pub = r["spkr"]
    ok = int(Decimal(pub).scaleb(DECIMALS)) == int(np.rint(g * 10 ** DECIMALS))
    k = tally.setdefault(int(r["age"]), [0, 0])
    k[0] += ok
    k[1] += 1
    d = float(pub) - g
    out.append({"row": i + 2, "age": r["age"], "lightlevel": r["lightlevel"], "contrast": r["contrast"],
                "published": pub, "generated": repr(float(g)), "diff": "0" if d == 0 else f"{d:.2e}"})

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(out)

for age, (ok, n) in sorted(tally.items()):
    lab = "WT" if age == 0 else f"{age} month"
    print(f"age {age} ({lab}): {ok} of {n} values reproduced; level {PARAMS[age][0]}, scale {PARAMS[age][1]}")
ok = sum(v[0] for v in tally.values())
n = sum(v[1] for v in tally.values())
print(f"\n{ok} of {n} published spkr values reproduced exactly at {DECIMALS} decimals "
      f"(set.seed({SEED}); rnorm({n_rows}) in R, six age groups in file order).")
sys.exit(0 if ok == n else 1)

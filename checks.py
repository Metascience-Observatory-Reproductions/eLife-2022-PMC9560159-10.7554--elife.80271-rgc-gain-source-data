"""Consistency checks on Figure 4--source data 1 (PMC9560159) that need no random number generator.

Run:  python checks.py      (numpy and scipy)
"""

import csv
from collections import Counter
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
NAME = "eLife-2022-PMC9560159-10.7554--elife.80271-rgc-gain-source-data"

with open(HERE / f"{NAME}.csv", encoding="utf-8", newline="") as f:
    rows = list(csv.DictReader(f))
text = [r["spkr"] for r in rows]
x = np.array([float(s) for s in text])
age = np.array([int(r["age"]) for r in rows])

print("1. Structure of the file")
print(f"   rows: {len(rows)}; columns: {', '.join(rows[0])}")
print(f"   light level values: {dict(Counter(r['lightlevel'] for r in rows))}")
print(f"   contrast values:    {dict(Counter(r['contrast'] for r in rows))}")
blocks = []
for a in sorted(set(age)):
    idx = np.where(age == a)[0]
    blocks.append((a, idx[0], idx[-1], len(idx)))
print("   age groups (rows are contiguous and in increasing age): "
      + "; ".join(f"age {a}: {n} rows ({s + 2}-{e + 2})" for a, s, e, n in blocks))
print(f"   contiguous: {all(e - s + 1 == n for a, s, e, n in blocks)}; "
      f"increasing: {list(age) == sorted(age)}")

print("\n2. Printed precision")
dec = Counter(len(s.split('.')[1]) if '.' in s else 0 for s in text)
print(f"   decimals printed: {dict(sorted(dec.items()))}")
last = Counter(int(s[-1]) for s in text if len(s.split('.')[1]) == 9)
n9 = sum(last.values())
print(f"   among the {n9} values with 9 printed decimals, last digit counts: {dict(sorted(last.items()))}")
n_short = len(text) - n9
print(f"   {n_short} values print fewer than 9 decimals ({n_short / len(text):.1%}); if 9 decimals are kept and a "
      f"trailing 0 is dropped, about 10% are expected")
chi_p = stats.chisquare([last.get(d, 0) for d in range(1, 10)] + [n_short])[1]
print(f"   last printed decimal vs a uniform digit 0-9 (dropped trailing zeros counted as digit 0): "
      f"chi-square p = {chi_p:.2f}")

print("\n3. Distribution within each age group")
print("   age      n     mean       sd       min       max   skew  ex.kurt  normality p")
means = {}
for a, s, e, n in blocks:
    v = x[age == a]
    means[a] = v.mean()
    p = stats.normaltest(v)[1]
    print(f"   {a:>3} {n:>6} {v.mean():8.4f} {v.std(ddof=1):8.4f} {v.min():9.4f} {v.max():9.4f} "
          f"{stats.skew(v):6.2f} {stats.kurtosis(v):8.2f}  {p:.3f}")
allz = np.concatenate([(x[age == a] - x[age == a].mean()) / x[age == a].std(ddof=1) for a, *_ in blocks])
print(f"   pooled standardised values: {np.mean(np.abs(allz) > 3)*len(allz):.0f} beyond 3 SD "
      f"(normal expectation {len(allz) * 2 * stats.norm.sf(3):.1f}); "
      f"{np.mean(np.abs(allz) > 2):.4f} beyond 2 SD (expected {2 * stats.norm.sf(2):.4f})")
all_p = [stats.normaltest(x[age == a])[1] for a, *_ in blocks]
print(f"   D'Agostino-Pearson normality test, smallest of six p-values: {min(all_p):.3f}")

print("\n4. Group means")
print("   mean falls with age at every step: "
      f"{all(means[a] > means[a + 1] for a in range(5))}; ratio of each mean to the age-0 mean: "
      + ", ".join(f"{means[a] / means[0]:.3f}" for a in range(6)))
print("   mean rounded to two decimals, versus the level fitted in replay.py:")
levels = {0: 1.25, 1: 1.17, 2: 1.03, 3: 0.95, 4: 0.89, 5: 0.81}
for a, s, e, n in blocks:
    v = x[age == a]
    se = v.std(ddof=1) / np.sqrt(n)
    print(f"     age {a}: sample mean {v.mean():.4f}, level {levels[a]:.2f}, "
          f"difference {v.mean() - levels[a]:+.4f} = {(v.mean() - levels[a]) / se:+.2f} standard errors")

print("\n5. Duplicates and ties")
print(f"   distinct values: {len(set(text))} of {len(text)}; "
      f"largest number of rows sharing a value: {max(Counter(text).values())}")
print(f"   rows whose value is also found in another age group: "
      f"{sum(1 for s in text if len({a for a, t in zip(age, text) if t == s}) > 1) if len(set(text)) < len(text) else 0}")

print("\n6. Row-to-row dependence")
for a, s, e, n in blocks:
    v = x[age == a]
    r1 = np.corrcoef(v[:-1], v[1:])[0, 1]
    print(f"   age {a}: lag-1 autocorrelation {r1:+.3f} (SE about {1 / np.sqrt(n):.3f})")

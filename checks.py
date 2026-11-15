"""Consistency checks that need no random-number generator (except check 4, which reads the
stream layout from groups.csv). Reads source_data.csv, groups.csv and compare.csv."""

import csv
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
src = list(csv.DictReader(open(HERE / "source_data.csv", encoding="utf-8")))
groups = list(csv.DictReader(open(HERE / "groups.csv", encoding="utf-8")))
cmp_rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8"))) if (HERE / "compare.csv").exists() else []
by_cell = {(r["sheet"], r["cell"]): r for r in src}
members = defaultdict(list)
for r in src:
    if r["group"]:
        members[r["group"]].append(r)


def decimals(text):
    return len(text.split(".")[1]) if "." in text else 0


print("1. Control groups are normalised to exactly 1.0")
ones = [g for g in groups if float(g["mean"]) == 1.0]
dev = max(abs(np.mean([float(m["value"]) for m in members[g["group"]]]) - 1) for g in ones)
print(f"   {len(ones)} of {len(groups)} groups have target mean 1.0 (sham, mock, empty vector or scrambled-LNA controls);")
print(f"   the largest departure of a published group mean from 1 is {dev:.1e} (rounding of the 6-decimal cells).")
print("   The captions say these are 'set as 1.0', so a mean of exactly 1 is expected and is not evidence by itself.")
print()

print("2. Groups whose mean and SD are both round numbers (at most 4 decimals; 6-decimal blocks, n >= 5)")
for g in groups:
    if g["sheet"] != "Figure S6" and int(g["mean_decimals"] or 9) <= 4 and int(g["sd_decimals"] or 9) <= 4 and int(g["n"]) >= 5:
        print(f"   {g['group']:16s} {g['panel']:10s} {g['row_label'][:10]:10s} {g['column_header'][:22]:22s} "
              f"mean {g['mean']:>8s}  SD {g['sd']:>7s}  (n={g['n']}, seed {g['seed']})")
print("   For example Figure 1G sham, Hif1a f/f: published mean 4.923, SD (ddof=0) 0.98, i.e. SEM 0.49 for n=5.\n")

print("3. Sign: groups where the published value is the absolute value of the generated one")
for g in groups:
    if g["abs_applied"] == "1":
        z = np.random.RandomState(int(g["seed"])).standard_normal(int(g["offset"]) + int(g["n"]))[int(g["offset"]):]
        gen = float(g["mean"]) + float(g["sd"]) * (z - z.mean()) / z.std()
        neg = [(m["cell"], round(float(x), 6)) for m, x in zip(members[g["group"]], gen) if x < 0]
        print(f"   {g['group']}: generated negatives (cell, value) = {neg}; published as their absolute values")
print()

print("4. Stream layout: blocks of one seed follow each other in the stream")
per_seed = defaultdict(list)
for g in groups:
    per_seed[int(g["seed"])].append((int(g["offset"]), int(g["n"]), g["group"], g["panel"]))
for seed, blocks in sorted(per_seed.items()):
    blocks.sort()
    sheets = sorted({b[2].split("!")[0] for b in blocks})
    gaps = []
    end = 0
    for off, n, grp, panel in blocks:
        if off > end:
            gaps.append(f"draws {end}-{off - 1}")
        end = max(end, off + n)
    print(f"   seed {seed:>5}: {len(blocks):2d} blocks, draws 0-{end - 1}, {', '.join(sheets)}"
          + (f"; unseen draws: {', '.join(gaps)}" if gaps else ""))
multi = [s for s, b in per_seed.items() if len({x[2].split('!')[0] for x in b}) > 1]
print(f"   {len(per_seed)} seeds; {len(multi)} of them are used in more than one sheet: {sorted(multi)}\n")

print("5. Precision: cells stored with fewer decimals than their block")
prec = {g["group"]: int(g["decimals"]) for g in groups}
short = [(r["sheet"], r["cell"], r["published"], round(float(r["generated"]), 7)) for r in cmp_rows
         if float(r["published"]) != round(float(r["generated"]), prec[r["group"]])]
full = sum(1 for r in cmp_rows if float(r["published"]) == round(float(r["generated"]), prec[r["group"]]))
print(f"   {full} of {len(cmp_rows)} reproduced cells equal the generated value rounded to the block's precision (6 decimals; 4 in Figure S6).")
print(f"   The other {len(short)} agree only at their own shorter stored precision:")
for s_ in short:
    print("    ", s_)
dropped = sum(1 for r in cmp_rows if decimals(r["published"]) < prec[r["group"]])
print(f"   {dropped} cells are stored with fewer decimals than their block (a trailing zero is dropped in the sheet).\n")

print("6. Cells in the workbook that no block explains")
cnt = Counter()
unmatched = defaultdict(Counter)
for r in src:
    d = decimals(r["value"])
    key = "matched" if r["group"] else "not matched"
    cnt[(key, min(d, 6) if d < 7 else 7)] += 1
    if not r["group"]:
        unmatched[r["sheet"]][d if d < 7 else 7] += 1
print("   numeric cells by stored decimals (7 means 7 or more):")
for k in ("matched", "not matched"):
    print("    ", k, {d: cnt[(k, d)] for d in range(0, 8) if cnt[(k, d)]})
print("   not matched, per sheet (decimals: cells):")
for sh, c in unmatched.items():
    print("    ", sh, dict(sorted(c.items())))
print()

print("7. The paper's own statistics for Figure 1m, n (miR-27b, miR-23b, miR-24; sham n=5, TAC n=8)")
ws_rows = {"Figure 1m (3p)": (64, 65, 66), "Figure 1n (5p)": (70, 71, 72)}
for name, rows in ws_rows.items():
    for r in rows:
        sham = [float(by_cell[("Figure 1", f"{c}{r}")]["value"]) for c in "BCDEF"]
        tac = [float(by_cell[("Figure 1", f"{c}{r}")]["value"]) for c in "JKLMNOPQ"]
        t = stats.ttest_ind(tac, sham)
        print(f"   {name} row {r} {by_cell[('Figure 1', f'B{r}')]['row_label']}"
              f" sham mean {np.mean(sham):.3f}, TAC mean {np.mean(tac):.3f}, ratio {np.mean(tac) / np.mean(sham):.2f}, "
              f"two-tailed unpaired t-test p = {t.pvalue:.2g}")
print("   Caption: 'n = 5 for sham and n = 8 for TAC ... ** P < 0.01; *** P < 0.001, two-tailed unpaired t-test';")
print("   text: 'a ~2.5-fold induction of miR-27b-3p/5p was noted'. The sheet's group sizes (5 and 8), the star levels and the fold changes are consistent with them.")
print()

print("8. Unmatched runs: do any other runs of 5-9 adjacent cells equal a standardised stream window?")
import re
def rc(c):
    m = re.match(r"([A-Z]+)(\d+)", c)
    n = 0
    for ch in m.group(1):
        n = n * 26 + ord(ch) - 64
    return n, int(m.group(2))
L = 80
seeds = sorted({int(g["seed"]) for g in groups} | set(range(200)) | {1234, 12345, 2022, 2023, 2024, 4321, 31337, 777, 999, 1000, 1111, 2222})
std = lambda a: (a - a.mean()) / a.std()
wins = {n: [] for n in range(5, 10)}
tags = {n: [] for n in range(5, 10)}
for sd in seeds:
    z = np.random.RandomState(sd).standard_normal(L)
    for n in wins:
        for o in range(L - n + 1):
            wins[n].append(std(z[o:o + n]))
            tags[n].append((sd, o))
wins = {n: np.array(v) for n, v in wins.items()}
free = defaultdict(list)
for r in src:
    if not r["group"]:
        c, row = rc(r["cell"])
        free[("row", r["sheet"], row)].append((c, float(r["value"])))
        free[("col", r["sheet"], c)].append((row, float(r["value"])))
n_runs, hits = 0, []
for key, lst in free.items():
    lst.sort()
    runs, cur = [], [lst[0]]
    for a in lst[1:]:
        if a[0] == cur[-1][0] + 1:
            cur.append(a)
        else:
            runs.append(cur)
            cur = [a]
    runs.append(cur)
    for run in runs:
        v = np.array([x for _, x in run])
        for n in range(5, 10):
            for i in range(len(v) - n + 1):
                sub = v[i:i + n]
                if sub.std() == 0:
                    continue
                n_runs += 1
                s_ = std(sub)
                for sgn in (1, -1):
                    d = np.abs(wins[n] - sgn * s_).max(axis=1)
                    j = int(np.argmin(d))
                    if d[j] < 1e-3:
                        hits.append((key, run[i][0], n, tags[n][j], float(d[j])))
print(f"   {n_runs} windows of 5-9 adjacent unmatched cells (rows and columns) tested against {len(seeds)} seeds x offsets 0-{L - 1}, sign +/-: {len(hits)} within 1e-3 after standardising.")
for h in hits:
    print("    ", h)
print("   (A window of draws is standardised, so this finds a group whose mean and SD are unknown; it cannot find groups longer than 9, other generators or transformed values.)")

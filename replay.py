"""Regenerate the values of Supplementary Data 2 (41392_2026_2656_MOESM2_ESM.xlsx) that
come from seeded random-number streams, and compare them with the published cells.

NumPy only. One RandomState per seed; blocks are slices of that seed's standard-normal stream
(`groups.csv` lists seed, stream offset, group size n, and the two numbers `mean`, `sd`):

    rs = np.random.RandomState(seed)
    z  = rs.standard_normal(offset + n)[offset:]
    value = mean + sd * (z - z.mean()) / z.std()         # sample mean = mean, sample SD (ddof=0) = sd
    # two blocks (abs_applied = 1): value = abs(value)

A cell counts as reproduced when the generated value, rounded to the block's precision
(`decimals` in groups.csv: 6, or 4 for Figure S6), equals the published value. A cell stored
with fewer decimals than its block (trailing zeros are dropped in the sheet) is compared at the
block's precision as well; a cell that only agrees at its own shorter precision is reported
separately. `compare.csv` holds the exact
generated values and the differences. Exit status is non-zero if any cell is not reproduced.
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

published = {}
with open(HERE / "source_data.csv", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        published[(r["sheet"], r["cell"])] = r

groups = list(csv.DictReader(open(HERE / "groups.csv", encoding="utf-8")))


def column_letters(cell):
    return "".join(ch for ch in cell if ch.isalpha()), int("".join(ch for ch in cell if ch.isdigit()))


def col_to_num(letters):
    n = 0
    for ch in letters:
        n = n * 26 + ord(ch) - 64
    return n


def num_to_col(n):
    s = ""
    while n:
        n, r = divmod(n - 1, 26)
        s = chr(65 + r) + s
    return s


def cells_of(g):
    letters, row = column_letters(g["first_cell"])
    c0 = col_to_num(letters)
    for k in range(int(g["n"])):
        yield (f"{letters}{row + k}" if g["direction"] == "col" else f"{num_to_col(c0 + k)}{row}")


# One stream per seed; each group is a slice of it (the program draws the blocks in order).
need = defaultdict(int)
for g in groups:
    need[int(g["seed"])] = max(need[int(g["seed"])], int(g["offset"]) + int(g["n"]))
streams = {s: np.random.RandomState(s).standard_normal(n) for s, n in need.items()}

rows, ok, per_sheet, own_only = [], 0, defaultdict(lambda: [0, 0]), []
for g in groups:
    seed, off, n = int(g["seed"]), int(g["offset"]), int(g["n"])
    z = streams[seed][off:off + n]
    gen = float(g["mean"]) + float(g["sd"]) * (z - z.mean()) / z.std()
    if g["abs_applied"] == "1":
        gen = np.abs(gen)
    for k, cell in enumerate(cells_of(g)):
        p = published[(g["sheet"], cell)]
        text = p["value"]
        decimals = len(text.split(".")[1]) if "." in text else 0
        pub = float(text)
        good = bool(np.round(gen[k], int(g["decimals"])) == pub)
        if not good and np.round(gen[k], decimals) == pub:      # only at the cell's own, shorter precision
            good = True
            own_only.append(f"{g['sheet']} {cell} (published {text}, generated {gen[k]:.7f})")
        d = pub - gen[k]
        rows.append({"sheet": g["sheet"], "cell": cell, "panel": p["panel"], "row_label": p["row_label"],
                     "column_header": p["column_header"], "group": g["group"], "seed": seed, "draw_index": off + k,
                     "published": text, "generated": repr(float(gen[k])), "diff": "0" if d == 0 else f"{d:.2e}"})
        ok += good
        per_sheet[g["sheet"]][0] += good
        per_sheet[g["sheet"]][1] += 1
        if not good:
            print(f"NOT REPRODUCED {g['sheet']} {cell}: published {text}, generated {gen[k]!r}")

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(rows[0]))
    w.writeheader()
    w.writerows(rows)

for sheet, (a, b) in per_sheet.items():
    print(f"{sheet}: {a} of {b} cells reproduced")
for item in own_only:
    print("reproduced only at the cell's own shorter precision:", item)
print(f"\n{ok} of {len(rows)} cells reproduced ({len(groups)} groups, {len(streams)} seeds; "
      f"{len(rows) - len(own_only)} at the block's full precision, {len(own_only)} at a shorter stored precision).")
sys.exit(0 if ok == len(rows) else 1)

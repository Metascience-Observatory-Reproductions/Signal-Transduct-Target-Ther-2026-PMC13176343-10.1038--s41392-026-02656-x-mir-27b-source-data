# Reproducing data in "Hypoxia-driven microRNA-27b underlies pathologic cardiac endoreplication in heart disease" with a random number generator

**Summary**

- 517 of the 1,997 numeric cells in the paper's supplementary workbook (Supplementary Data 2, labelled "Raw data", `41392_2026_2656_MOESM2_ESM.xlsx`) equal the output of NumPy's legacy `RandomState` normal generator. They form 106 blocks of 3–8 adjacent cells (a sham, TAC, knockout or treatment group in one panel) across sheets Figure 1, 2, 4, 5, S1, S3 and S6.
- Recipe: one stream per seed (29 seeds, e.g. 789, 987, 3333); each block is a consecutive slice of `standard_normal`, standardised and rescaled to the block's mean and SD. 516 cells equal the generated value rounded to the block's precision (6 decimals; 4 in Figure S6); one (Figure 1 `K27`) agrees only at its own 4-decimal precision.
- The paper presents these cells as per-animal or per-replicate measurements ("Data is normalized to sham-operated control mice (set as 1.0). n = 5 for sham and n = 8 for TAC; data shown is mean ± SD"). It does not say they were simulated or generated.
- The mean and SD of each block were fitted to the published cells. In 9 blocks they are round numbers (for example mean 4.923 and SD 0.98 for five values with six decimals), which a measured sample would not give.
- 1,480 numeric cells, including every cell of Figures 3 and 6, S5 and S8, are not reproduced (see "Not explained").

## Paper

Mirtschink P, Yuan T, Bischof C, Pham MD, Zhu C, Ware A, Mao Y, Wu M, Rogg E-M, Bottermann K, Gonzalez-Gonoggia S, Berthonneche C, Gercken B, Hagag E, Strassburger K, Sossalla S, Stehr SN, Abplanalp W, Zamboni N, Martelli F, Pedrazzini T, Stoffel M, Dimmeler S, Krishnan J. "Hypoxia-driven microRNA-27b underlies pathologic cardiac endoreplication in heart disease". *Signal Transduction and Targeted Therapy* 11, article 179 (2026). DOI: [10.1038/s41392-026-02656-x](https://doi.org/10.1038/s41392-026-02656-x). Europe PMC: [PMC13176343](https://europepmc.org/article/PMC/PMC13176343).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Table or Dataset

Supplementary Data 2 is listed in the article as "Raw data". It has one sheet per main or supplementary figure, with the numbers of each panel in rows or columns under a label such as "Figure 1M". `source_data.csv` transcribes all 1,997 numeric cells (sheet, cell, panel, row label, column header, value) and was checked cell by cell against the workbook. Figure 1l–n reports "Relative mRNA expression of Aopep (l), mature miR-27b-3p, miR-23b-3p and miR-24-3p (m), and miR27b-5p, miR23b-5p and miR24-5p (m) from ventricular lysates of wild-type C57BL/6 J mice subjected to sham or TAC surgery", and the Results say "a ~2.5-fold induction of miR-27b-3p/5p was noted (Fig. 1l–n)". The Data availability statement says "The data supporting the findings of this study are available within the article and its Supplementary Information files. Source data underlying the main and supplementary figures are available from the corresponding author upon reasonable request." The text uses "randomly assigned" only for allocating mice to groups.

## Finding

The complete program below regenerates all 517 cells. Each `run(seed, panel, ...)` call seeds NumPy's legacy generator once and draws that panel's blocks in order; each block is standardised and rescaled to its own mean and SD. There are 35 calls for 29 seeds: six seeds are set again, from draw 0, for a panel in another figure. A bare number skips that many draws.

```python
import re
import numpy as np

values = {}                                   # (sheet, cell) -> generated value

def col(s):                                   # "AB" -> 28
    return sum(26 ** i * (ord(ch) - 64) for i, ch in enumerate(reversed(s)))

def letters(n):                               # 28 -> "AB"
    return letters((n - 1) // 26) + chr(65 + (n - 1) % 26) if n else ""

def cells(rng):                               # "B26:F26" -> B26, C26, D26, E26, F26 (a row or a column)
    (c0, r0), (c1, r1) = re.findall(r"([A-Z]+)(\d+)", rng)
    if r0 == r1:
        return [f"{letters(c)}{r0}" for c in range(col(c0), col(c1) + 1)]
    return [f"{c0}{r}" for r in range(int(r0), int(r1) + 1)]

def run(seed, panel, *blocks):
    """Seed NumPy once, then draw the panel's blocks in order. A block is (cells, mean, sd), plus
    "abs" when the published cells are absolute values; a bare number k skips k draws."""
    rs = np.random.RandomState(seed)          # same stream as np.random.seed(seed)
    sheet = "Figure " + panel[:-1]
    for b in blocks:
        if isinstance(b, int):
            rs.standard_normal(b)
            continue
        rng, mean, sd, *flag = b
        where = cells(rng)
        z = rs.standard_normal(len(where))
        v = mean + sd * (z - z.mean()) / z.std()        # rescaled to the block's mean and SD
        if flag:
            v = np.abs(v)
        for cell, x in zip(where, v):
            values[(sheet, cell)] = round(float(x), 4 if sheet == "Figure S6" else 6)

run(3333, "1G", ("B26:F26", 4.923, 0.98), ("G26:K26", 4.612, 0.8), ("B27:F27", 0.6986, 0.07),
    ("G27:K27", 3.8047, 1.19))
run(5555, "1H", ("A31:A35", 6.2104, 1.3204), ("B31:B35", 1.28, 0.44))
run(42, "1L", ("A53:A57", 1.0, 0.0943675), ("B53:B60", 1.2858371, 0.1673483))
run(789, "1M", ("B64:F64", 1.0, 0.080603), ("J64:Q64", 2.406899, 0.621713),
    ("B65:F65", 1.0, 0.445487), ("J65:Q65", 1.0147246, 0.246621), ("B66:F66", 1.0, 0.2964212),
    ("J66:Q66", 0.9404825, 0.396571))
run(987, "1N", ("B70:F70", 1.0, 0.180126), ("J70:Q70", 2.553307, 0.7641406),
    ("B71:F71", 1.0, 0.3228112), ("J71:Q71", 1.1943546, 1.2892472, "abs"),
    ("B72:F72", 1.0, 0.3285264), ("J72:Q72", 1.154577, 1.2695571, "abs"))
run(909, "1O", ("A76:A80", 1.0, 0.1232459), ("B76:B80", 0.7083797, 0.087487))
run(2025, "1P", ("B84:F84", 1.0, 0.1378473), 5, ("B85:F85", 1.0, 0.206365),
    ("G85:K85", 1.035512, 0.1433996), ("B86:F86", 1.0, 0.0875582), ("G86:K86", 0.810946, 0.067983))
run(606, "1P", 5, ("G84:K84", 2.276612, 0.378475))
run(333, "1Q", ("B90:F90", 1.0, 0.193259), 5, ("B91:F91", 1.0, 0.2575113),
    ("G91:K91", 0.9988384, 0.13016), ("B92:F92", 1.0, 0.217777), ("G92:K92", 0.928017, 0.240708))
run(505, "1Q", 5, ("G90:K90", 1.8428193, 0.4194386))
run(111, "1V", ("B108:D108", 1.0, 0.045946), ("E108:G108", 0.893458, 0.033572),
    ("B109:D109", 1.0979572, 0.108869), ("E109:G109", 6.0280037, 0.486552), 3,
    ("E110:G110", 24.159205, 1.8665971))
run(7777, "2J", ("B36:G36", 1.0, 0.1403245), ("I36:M36", 1.1, 0.1399463),
    ("B37:H37", 2.587051, 0.1624723), ("I37:M37", 2.7, 0.3))
run(8888, "2L", ("B46:G46", 1.0, 0.1248454), ("I46:M46", 0.949961, 0.1664371),
    ("P46:V46", 1.785824, 0.2355435), ("W46:AA46", 1.837449, 0.24466))
run(9999, "2L", ("B47:G47", 1.0, 0.0870343), ("I47:M47", 0.5528924, 0.0134054),
    ("P47:V47", 1.584444, 0.078476), ("W47:AA47", 1.003431, 0.1046357))
run(10101, "2L", ("B48:G48", 1.0, 0.0942348), ("I48:M48", 1.456645, 0.1943676),
    ("P48:V48", 0.2342607, 0.1046358), ("W48:AA48", 2.176616, 0.4935456))
run(1212, "2N", ("A52:A56", 1.0, 0.0925367), ("B52:B56", 0.458984, 0.07092),
    ("C52:C56", 1.0, 0.06), ("D52:D56", 0.2868504, 0.015039))
run(1717, "2O", ("B60:F60", 1.0, 0.0581612), ("G60:K60", 0.9008765, 0.101223),
    ("B61:F61", 0.3880744, 0.043327), ("G61:K61", 0.686705, 0.0736137),
    ("L60:P60", 1.186904, 0.0750686), ("L61:P61", 1.2509308, 0.144715))
run(123, "4K", ("B18:F18", 1.0, 0.0870825), ("J18:N18", 1.0375803, 0.1096126))
# seed 42 again, from draw 0: the same stream as Figure 1L
run(42, "5A", ("B3:F3", 1.0089915, 0.012409))
# seed 123 again, from draw 0: the same stream as Figure 4K
run(123, "5D", ("A17:E17", 1.0, 0.0209924), ("F17:J17", 1.786189, 0.1709094))
run(2026, "S1E", ("B24:F24", 1.0, 0.104382), ("G24:K24", 1.9569714, 0.0798756))
# seed 3333 again, from draw 0: the same stream as Figure 1G
run(3333, "S1E", ("B25:F25", 1.0, 0.0687593), ("G25:K25", 0.8674214, 0.109876))
run(4444, "S1E", ("B26:F26", 1.0, 0.050775), ("G26:K26", 0.965589, 0.1100861))
# seed 5555 again, from draw 0: the same stream as Figure 1H
run(5555, "S1F", ("B30:F30", 1.0, 0.0809257), ("G30:K30", 1.924696, 0.1874437))
run(6666, "S1F", ("B31:F31", 1.0, 0.1016), ("G31:K31", 1.0191775, 0.2249255))
# seed 7777 again, from draw 0: the same stream as Figure 2J
run(7777, "S1F", ("B32:F32", 1.0, 0.078856), ("G32:K32", 1.0880818, 0.240036))
run(4242, "S1G", ("B36:D36", 1.0, 0.0666523), ("E36:G36", 0.44405, 0.02714),
    ("H36:J36", 1.859113, 0.3106135), ("K36:M36", 0.340764, 0.0204417))
run(9090, "S1G", ("B37:D37", 1.0, 0.1070584), ("E37:G37", 0.558432, 0.1410611),
    ("H37:J37", 2.121857, 0.4887062), ("K37:M37", 0.744347, 0.0632101))
run(9213, "S1G", ("B38:D38", 1.0, 0.185206), ("E38:G38", 1.12522, 0.327154),
    ("H38:J38", 2.783383, 0.608643), ("K38:M38", 0.9872417, 0.035378))
run(12345, "S1G", ("B39:D39", 1.0, 0.1686155), ("E39:G39", 0.614479, 0.0219307),
    ("H39:J39", 2.277638, 0.5406947), ("K39:M39", 0.955976, 0.0726702))
# seed 2026 again, from draw 0: the same stream as Figure S1E
run(2026, "S3I", ("B27:E27", 1.0, 0.0697831), ("F27:I27", 1.043615, 0.22839),
    ("B28:E28", 1.4573402, 0.077829), ("F28:I28", 1.134979, 0.1784804))
run(3, "S6B", ("B8:F8", 1.0, 0.13861))
run(4, "S6B", ("G8:K8", 0.94102, 0.114))
run(1, "S6B", ("B9:F9", 3.4834, 0.6888))
run(2, "S6B", ("G9:K9", 1.1291, 0.07795))

print(len(values), "cells")                   # 517 cells
print(values[("Figure 1", "B64")], values[("Figure 1", "J64")])   # 0.893777 1.663036
```

- **Layout.** `groups.csv` lists the same 106 blocks with their row and column labels, stream offsets and precision; `replay.py` reads it and compares every cell. Within a panel the blocks follow each other in the stream without a gap, except five skips (Figure 1P, 1Q and 1V; for example seed 2025 skips draws 5–9, and seed 606 starts at draw 5).
- **Ranges.** The 517 published values run from 0.065 to 25.7; all are positive.
- **Sign.** In two blocks (Figure 1N, miR-23b and miR-24, TAC) the published cells are the absolute values of the generated ones; 3 generated values are negative (for example `N71` generates −0.409401, published 0.409401).
- **Derived values.** None; every reproduced cell is a direct generated value.
- The paper does not say these cells were simulated or generated.

Run `python replay.py`. It exits non-zero on any mismatch and prints, last:

`517 of 517 cells reproduced (106 groups, 29 seeds; 516 at the block's full precision, 1 at a shorter stored precision).`

## Published vs generated values

Figure 1M, row miR-27b (seed 789, draws 0–12; `compare.csv` has all 517 cells with exact generated values):

<table>
<tr><th rowspan="2">cell</th><th rowspan="2">panel, row, column</th><th colspan="2">stream</th><th colspan="3">value</th></tr>
<tr><th>seed</th><th>draw</th><th>published</th><th>generated</th><th>diff</th></tr>
<tr><td>B64</td><td>Figure 1M, miR-27b, sham</td><td>789</td><td>0</td><td>0.893777</td><td>0.893777</td><td>2.24e-07</td></tr>
<tr><td>C64</td><td>Figure 1M, miR-27b, sham</td><td>789</td><td>1</td><td>0.930299</td><td>0.930299</td><td>6.15e-08</td></tr>
<tr><td>D64</td><td>Figure 1M, miR-27b, sham</td><td>789</td><td>2</td><td>1.049545</td><td>1.049545</td><td>1.90e-07</td></tr>
<tr><td>E64</td><td>Figure 1M, miR-27b, sham</td><td>789</td><td>3</td><td>1.117513</td><td>1.117513</td><td>4.61e-09</td></tr>
<tr><td>F64</td><td>Figure 1M, miR-27b, sham</td><td>789</td><td>4</td><td>1.008866</td><td>1.008866</td><td>-4.81e-07</td></tr>
<tr><td>J64</td><td>Figure 1M, miR-27b, TAC</td><td>789</td><td>5</td><td>1.663036</td><td>1.663036</td><td>-1.97e-09</td></tr>
<tr><td>K64</td><td>Figure 1M, miR-27b, TAC</td><td>789</td><td>6</td><td>2.426046</td><td>2.426046</td><td>2.11e-07</td></tr>
<tr><td>L64</td><td>Figure 1M, miR-27b, TAC</td><td>789</td><td>7</td><td>1.94891</td><td>1.94891</td><td>4.36e-07</td></tr>
<tr><td>M64</td><td>Figure 1M, miR-27b, TAC</td><td>789</td><td>8</td><td>1.70364</td><td>1.70364</td><td>-1.66e-07</td></tr>
<tr><td>N64</td><td>Figure 1M, miR-27b, TAC</td><td>789</td><td>9</td><td>3.140588</td><td>3.140588</td><td>-1.77e-07</td></tr>
<tr><td>O64</td><td>Figure 1M, miR-27b, TAC</td><td>789</td><td>10</td><td>2.959669</td><td>2.959669</td><td>-1.50e-07</td></tr>
<tr><td>P64</td><td>Figure 1M, miR-27b, TAC</td><td>789</td><td>11</td><td>3.343296</td><td>3.343296</td><td>-1.02e-07</td></tr>
<tr><td>Q64</td><td>Figure 1M, miR-27b, TAC</td><td>789</td><td>12</td><td>2.070007</td><td>2.070007</td><td>-5.12e-08</td></tr>
</table>

Figure 1G sham, Hif1α f/f (`B26:F26`, seed 3333, draws 0–4, block mean 4.923, SD 0.98) is also in `compare.csv`.

Reproduced cells per sheet: Figure 1 206 of 370 numeric cells, Figure 2 142 of 298, Figure 3 0 of 154, Figure 4 10 of 200, Figure 5 15 of 150, Figure 6 0 of 231, Figure S1 108 of 158, Figure S3 16 of 98, Figure S5 0 of 100, Figure S6 20 of 116, Figure S8 0 of 122.

## Blocks by seed

All 106 blocks use the same generator, NumPy's legacy normal generator (`np.random.RandomState(seed).standard_normal`), with 29 different seeds. Each row lists one seed's blocks in stream order; draws are 0-based positions in that seed's stream. `groups.csv` has each block's row and column labels, mean, SD and precision.

| seed | blocks | cells | draws used | panels and cells (* absolute values) |
|---|---|---|---|---|
| 3333 | 6 | 30 | 0–19 | 1G B26:F26, G26:K26, B27:F27, G27:K27; S1E B25:F25, G25:K25 |
| 5555 | 4 | 20 | 0–9 | 1H A31:A35, B31:B35; S1F B30:F30, G30:K30 |
| 42 | 3 | 18 | 0–12 | 1L A53:A57, B53:B60; 5A B3:F3 |
| 789 | 6 | 39 | 0–38 | 1M B64:F64, J64:Q64, B65:F65, J65:Q65, B66:F66, J66:Q66 |
| 987 | 6 | 39 | 0–38 | 1N B70:F70, J70:Q70, B71:F71, J71:Q71*, B72:F72, J72:Q72* |
| 909 | 2 | 10 | 0–9 | 1O A76:A80, B76:B80 |
| 2025 | 5 | 25 | 0–4, 10–29 | 1P B84:F84, B85:F85, G85:K85, B86:F86, G86:K86 |
| 606 | 1 | 5 | 5–9 | 1P G84:K84 |
| 333 | 5 | 25 | 0–4, 10–29 | 1Q B90:F90, B91:F91, G91:K91, B92:F92, G92:K92 |
| 505 | 1 | 5 | 5–9 | 1Q G90:K90 |
| 111 | 5 | 15 | 0–11, 15–17 | 1V B108:D108, E108:G108, B109:D109, E109:G109, E110:G110 |
| 7777 | 6 | 33 | 0–22 | 2J B36:G36, I36:M36, B37:H37, I37:M37; S1F B32:F32, G32:K32 |
| 8888 | 4 | 23 | 0–22 | 2L B46:G46, I46:M46, P46:V46, W46:AA46 |
| 9999 | 4 | 23 | 0–22 | 2L B47:G47, I47:M47, P47:V47, W47:AA47 |
| 10101 | 4 | 23 | 0–22 | 2L B48:G48, I48:M48, P48:V48, W48:AA48 |
| 1212 | 4 | 20 | 0–19 | 2N A52:A56, B52:B56, C52:C56, D52:D56 |
| 1717 | 6 | 30 | 0–29 | 2O B60:F60, G60:K60, B61:F61, G61:K61, L60:P60, L61:P61 |
| 123 | 4 | 20 | 0–9 | 4K B18:F18, J18:N18; 5D A17:E17, F17:J17 |
| 2026 | 6 | 26 | 0–15 | S1E B24:F24, G24:K24; S3I B27:E27, F27:I27, B28:E28, F28:I28 |
| 4444 | 2 | 10 | 0–9 | S1E B26:F26, G26:K26 |
| 6666 | 2 | 10 | 0–9 | S1F B31:F31, G31:K31 |
| 4242 | 4 | 12 | 0–11 | S1G B36:D36, E36:G36, H36:J36, K36:M36 |
| 9090 | 4 | 12 | 0–11 | S1G B37:D37, E37:G37, H37:J37, K37:M37 |
| 9213 | 4 | 12 | 0–11 | S1G B38:D38, E38:G38, H38:J38, K38:M38 |
| 12345 | 4 | 12 | 0–11 | S1G B39:D39, E39:G39, H39:J39, K39:M39 |
| 3 | 1 | 5 | 0–4 | S6B B8:F8 |
| 4 | 1 | 5 | 0–4 | S6B G8:K8 |
| 1 | 1 | 5 | 0–4 | S6B B9:F9 |
| 2 | 1 | 5 | 0–4 | S6B G9:K9 |
| **total** | **106** | **517** | | |

**The same draws in two figures.** Six seeds (42, 123, 2026, 3333, 5555, 7777) start again from draw 0 in a second sheet, so blocks in different figures take the same draws. For example, Figure 1G sham Hif1α f/f (`B26:F26`) and Figure S1E miR-23b mock (`B25:F25`) are both seed 3333 draws 0–4: rescaled to different means and SDs, but the same pattern once standardised. The same holds, block for block, for Figure 1H with Figure S1F (seed 5555), Figure 4K with Figure 5D (seed 123) and the first block of Figure 1L with Figure 5A (seed 42). In Figure 2J with Figure S1F (seed 7777) and Figure S1E with Figure S3I (seed 2026) the blocks have different sizes, so they share only part of their draws.

## Supporting observations (`python checks.py`)

1. **Controls.** 36 of 106 blocks have mean 1.0 (largest departure 3.3e-07 from rounding). This is expected from the captions and is not evidence by itself.
2. **Round parameters.** 9 six-decimal blocks (n ≥ 5) have a mean and SD with at most 4 decimals, for example Figure 1G sham Hif1α f/f (4.923, 0.98), sham Hif1α cKO (4.612, 0.8), TAC Hif1α f/f (0.6986, 0.07), TAC Hif1α cKO (3.8047, 1.19), Figure 1H Vhl cKO (1.28, 0.44), Figure 2J T3 miR-27b-5p LNA (2.7, 0.3). No generator is involved in this observation.
3. **Absolute values.** The two sign cases above. Their generated blocks have mean 1.1943546, SD 1.2892472 and mean 1.154577, SD 1.2695571 before the sign is dropped.
4. **Stream layout.** 29 seeds; 6 of them (42, 123, 2026, 3333, 5555, 7777) are used in more than one sheet. Seeds 111, 333, 505, 606 and 2025 have draws that no block uses (for example seed 505 draws 0–4).
5. **Precision.** 46 cells are stored with fewer decimals than their block (a trailing zero dropped); they still equal the generated value at the block's precision, except `K27`.
6. **Decimals.** All 517 reproduced cells have 4–6 stored decimals. The unreproduced cells include 513 with seven or more decimals and many integers.
7. **The paper's statistics.** Recomputed from the sheet, Figure 1M/N (n = 5 sham, n = 8 TAC, two-tailed unpaired t-test): miR-27b-3p TAC/sham ratio 2.41, p = 0.00073; miR-27b-5p 2.55, p = 0.0017; miR-23b and miR-24 p = 0.95, 0.8 (3p) and 0.62, 0.24 (5p). These agree with the caption's group sizes, its star levels and the "~2.5-fold" in the text.
8. **Other windows.** Of 2,764 windows of 5–9 adjacent unreproduced cells tested against 233 seeds (offsets 0–79, either sign) after standardising, none matches within 1e-3.

## Not explained

- **Where the mean and SD come from.** Each block's mean and SD were chosen to fit its published cells (the roundest values that reproduce them, up to 7 decimals; `groups.csv` lists their decimals). Outside the blocks of check 2 they are not round, so only the standardised pattern is tested there. They may be the summary statistics of original measurements, but this was not checked.
- **`K27` (Figure 1G, TAC, Hif1α cKO).** Published 2.9686, generated 2.9686051: equal at 4 decimals but not at the block's 6, while the other four cells of the row have six.
- **Unreproduced cells (1,480).** All of Figures 3, 6, S5 and S8, and the remaining cells of the other sheets. Check 8 found no further stream window; other generators, transformations and groups longer than 9 cells were not searched here.
- **Unused draws** in seeds 111 (12–14), 333 (5–9), 505 (0–4), 606 (0–4) and 2025 (5–9).
- **How the values reached the workbook**, and why 29 different seeds (for example 42, 789, 2025, 3333, 12345) were used.

## Open checks

- Compare the values with the authors' original data (offered "upon reasonable request"); not requested.
- Look for an earlier version (thesis, preprint) with the same panels; none was searched.
- Check whether the published figures are drawn from these cells.
- Screen the unreproduced cells with other generators.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Technical notes

- The generator is `numpy_legacy:normal:even` (`np.random.RandomState(seed).standard_normal`, polar method; two normals per pair of uniforms). Offsets count normals, not 32-bit words. Because each block is standardised, its mean and SD are stored in `groups.csv` rather than fixed in code.
- The generated kit below lists the four TAC rows of Figure 1M/N (seeds 789 and 987) with their fitted maps (`a + b * z`, for example `2.377428 + 0.723126 * z`); they are the same values as the standardised draws above, with the standardisation folded into `a` and `b`. The repo's own `replay.py` covers all 517 cells.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41392_2026_2656_MOESM2_ESM.xlsx [Figure 1], row 'miR-27b' | `np.random.seed(789)`, then `np.random.normal(2.377428, 0.723126, 13)` | — | 5–12 | 8 of 8 |
| F1B2 | 41392_2026_2656_MOESM2_ESM.xlsx [Figure 1], row 'miR-24' | `np.random.seed(789)`, then `np.random.normal(0.7025923, 0.4747214, 39)` | — | 31–38 | 8 of 8 |
| F1B3 | 41392_2026_2656_MOESM2_ESM.xlsx [Figure 1], row 'miR-23b' | `np.random.seed(789)`, then `np.random.normal(0.9273942, 0.2768505, 26)` | — | 18–25 | 8 of 8 |
| F2B1 | 41392_2026_2656_MOESM2_ESM.xlsx [Figure 1], row 'miR-27b' | `np.random.seed(987)`, then `np.random.normal(2.4695452, 0.9198605, 13)` | — | 5–12 | 8 of 8 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `source_data.csv` | the workbook's 1,997 numeric cells, transcribed |
| `groups.csv` | the 106 blocks: seed, stream offset, size, mean, SD, precision |
| `replay.py` | regenerates the 517 cells with NumPy and compares them; writes `compare.csv` |
| `compare.csv` | published, generated and difference for each reproduced cell |
| `checks.py` | the supporting observations above |
| `requirements.txt` | `numpy`, `scipy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgements). "This work was supported by the Medical Research Council (MRC MCUP1102/4), SFB-TRR 267 (Non-coding RNA in the cardiovascular system) and the European Innovation Council (GA: 822455) to J.K., the LOEWE Center for Cell and Gene Therapy, the Messer Foundation, and the German Research Foundation (Exc2026) to S.D. and J.K., the European Research Council (Angiolnc) to S.D., and the Foundation for Pathobiochemistry and Molecular Diagnostics to P.M., and the DAAD GERLS Scholarship to E.H. F.M. is supported by the Italian Ministry of Health (“Ricerca Corrente”, RF-2019-12368521, The Italian Cardiology Network IRCCS RCR-2021-23671212)."

# Subcooled boiling in a heated tube: measured void fractions

`bartolomei1982_void.csv` holds the measured cross-section averaged void
fraction over the equilibrium quality of the subcooled and saturated
boiling of water in a vertical tube heated over its length, Bartolomei
et al. (1982): tube inner diameter 12 mm, wall 2 mm, heated length
1.5 m, up-flow; void uncertainty ±0.04. Six cases, 107 points:

| Case | p (MPa) | G (kg/(m² s)) | q (MW/m²) | T_in (K) | points |
|---|---|---|---|---|---|
| B-5 | 6.81 | 998 | 0.44 | 521 | 16 |
| B-7 | 6.84 | 961 | 1.13 | 466 | 17 |
| B-9 | 7.01 | 996 | 1.98 | 434 | 24 |
| B-11 | 14.74 | 1847 | 0.77 | 598 | 20 |
| B-12 | 14.75 | 2123 | 1.13 | 583 | 19 |
| B-13 | 14.70 | 2014 | 1.72 | 545 | 11 |

| Column | Content |
|---|---|
| `case` | case name of Zou et al. (Table 1 there) |
| `p_MPa`, `G_kg_m2s`, `q_MW_m2`, `T_inlet_K` | operating conditions |
| `x_e` | equilibrium quality |
| `void` | measured void fraction (a few points are slightly negative, as published) |

**Source.** The original paper is not open; the points come from Fig. 5
of L. Zou, H. Zhao and H. Zhang, "Newton–Krylov Method in Solving
Drift-flux Two-phase Flow Problems for Both Pre-CHF and Post-CHF
Conditions", Idaho National Laboratory, INL/JOU-17-42573 (February
2018), OSTI 1480427 (a US government work), which reproduces the
measurements. That figure is vector graphics: the marker
centres were read from the PDF drawing commands (pdfplumber) and mapped
with the axes frame, a resolution of about 0.001 in both axes, no
eyeballing (2026-11-28). The extraction script is kept with the project
files of the tube boiling stages.

**Reference.** G. G. Bartolomei et al., "An experimental investigation
of true volumetric vapor content with sub-cooled boiling in tubes",
Thermal Engineering 29 (3), 1982, pp. 132–135 (as cited by Zou et al.).

**Licence.** Measured values are facts; the table is an independent
reading of a figure of a US government report and is redistributed with
this repository (MIT). Cite Bartolomei et al. (1982) when you use it.

Used by `examples/studies/boiling_pipe/compare.py` (stage MP4, D359).

# Radiation reference cases (`examples/cases/radiation/`)

Part of the [Case catalogue](../cases.md): line-by-line reference cases of gas radiation (RA3), run by the tool `radiation.lbl` (`foehn call radiation.lbl --input <file>.json`, inputs in [`examples/cases/tools/`](tools.md)). A case is a TOML file with an `[lbl]` table. It writes `lbl.json` and CSV files into its output folder ([recipe 383](../recipes/radiation.md#line-by-line)). Radiation inside flow runs is set in the flow case (`[radiation]`, [flow keys](flow-keys.md)).

| Case | What it is | Discussed in |
|---|---|---|
| `lbl_synthetic_slab.toml` | a non-isothermal, non-homogeneous slab of 1 m (20 layers, 400 to 1782 K) between cold black walls, open synthetic gas: the exact line-by-line slab and spectral Monte Carlo | [gallery 383](../gallery/radiation.md#line-by-line) |
| `lbl_synthetic_fsck_wsgg.toml` | the slab of `lbl_synthetic_slab.toml` solved exactly, with FSCK (32 g points) and with our own WSGG coefficients fitted to the line-by-line emissivities; k-distributions of every state at four Planck temperatures | [gallery 385](../gallery/radiation.md#fsck-wsgg), [recipe 385](../recipes/radiation.md#fsck-wsgg) |
| `lbl_synthetic_slw.toml` | the same slab solved exactly, with FSCK (32 g points) and with the SLW model (10 grey gases, plus a convergence sweep from 1 to 60 gases); ALBDF tables F(C) of every state at four blackbody temperatures | [gallery 386](../gallery/radiation.md#slw-albdf), [recipe 386](../recipes/radiation.md#slw-albdf) |
| `lbl_synthetic_tables.toml` | the same slab with FSCK (32 g points) and SLW (20 grey gases) look-up tables over 11 temperatures (300 to 2000 K) and 5 × 5 mole fractions of H2O and CO2, written as JSON and solved against the direct models and the exact slab | [gallery 387](../gallery/radiation.md#kdist-tables), [recipe 387](../recipes/radiation.md#kdist-tables) |
| `lbl_flue_gas_tables.toml` | the FSCK (16 g points) and SLW (10 grey gases) tables of the flue-gas duct: open synthetic gas, 8 temperatures from 300 to 1700 K and 3 × 3 mole fractions of H2O (0.05 to 0.15) and CO2 (0.03 to 0.09), reference 1500 K; written as `flue_gas_fsck.json` and `flue_gas_slw.json`, copied to `examples/cases/flow` | [gallery 387a](../gallery/radiation.md#kdist-flow), [recipe 387a](../recipes/radiation.md#kdist-flow) |
| `lbl_hitemp_tables.toml` | the FSCK (16 g points) and SLW (10 grey gases) tables of real flue gas from HITEMP (H2O 2010, CO2 2024; the line lists cut by `tools/data/extract_hitemp.py`, not in the repository, in a folder `hitemp` next to it), same axes as above; written as `hitemp_fsck.json` and `hitemp_slw.json`, copied to `examples/cases/flow`; about one hour | [gallery 387f](../gallery/radiation.md#kdist-hitemp), [recipe 387f](../recipes/radiation.md#kdist-hitemp) |
| `lbl_synthetic_multigroup.toml` | the slab of `lbl_synthetic_slw.toml` with multi-group FSCK: 4 spectral groups of 8 g points (`fsck = { points = 8, groups = 4 }`), wall fluxes within 1.2 % of the exact slab where one k-distribution of 32 points is 5.6 and 9.6 % low | [gallery 393c](../gallery/radiation.md#kdist-multigroup), [recipe 393c](../recipes/radiation.md#kdist-multigroup) |
| `lbl_hitemp_slab.toml` | the same slab with real H2O/CO2 from HITEMP (the line lists outside the repository, as for `lbl_hitemp_tables.toml`): exact, multi-group FSCK (4 × 8), SLW and our WSGG fit; about 25 minutes | [gallery 393c](../gallery/radiation.md#kdist-multigroup) |
| `lbl_hitemp_tables_groups.toml` | the multi-group FSCK table of real flue gas from HITEMP (4 groups of 8 g points, 32 grey gases; same axes as `lbl_hitemp_tables.toml`), written as `hitemp_fsck_groups.json`; about one hour | [gallery 393c](../gallery/radiation.md#kdist-multigroup), [recipe 393c](../recipes/radiation.md#kdist-multigroup) |
| `lbl_synthetic_box.toml` | a box of 2 m × 1.2 m × 1 m with a hot zone and core off the centre, one grey wall: spectral Monte Carlo on 19 200 cells | [gallery 383](../gallery/radiation.md#line-by-line), [recipe 383](../recipes/radiation.md#line-by-line) |

<a id="lbl-keys"></a>
## Line-by-line case-file keys

Wavenumbers in cm⁻¹, everything else in SI units.

| Key | Meaning |
|---|---|
| `[lbl] lines` | line lists in the 160-character HITRAN/HITEMP format (plain `.par`), relative to the case file |
| `[[lbl.synthetic]] molecule`, `centres`, `seed` | an open synthetic list of two statistical bands filed as `H2O` or `CO2` (not that molecule's spectrum) |
| `[lbl] partition` | partition sums by molecule (`H2O`, or `H2O/2` for an isotopologue): a TIPS file of two columns T Q, or `rigid-rotor` (synthetic lists only); an isotopologue without its own entry takes the ratio Q(T)/Q(296) of the first one of its molecule |
| `[lbl] grid` | `start`, `end`, `step` of the wavenumber grid |
| `[lbl] wing` | line cut from the centre (default 25) |
| `[lbl] coarse` | the wings on a grid this many fine steps wide, interpolated (default 10; 1: every point exact) |
| `[lbl] profile` | `voigt` (default) or `lorentz` |
| `[lbl] min_intensity`, `min_intensity_296` | lines weaker than this at the state temperature, or at 296 K while reading, are left out (default 0: all) |
| `[lbl] spectrum_every` | every n-th grid point into `spectra.csv` and `slab_spectral_flux.csv` (default 10; 0: none) |
| `[[lbl.state]] name`, `temperature`, `pressure`, `mole_fractions` | a gas state; pressure default 101 325 Pa; the rest of the mixture is a transparent gas that broadens like air |
| `[lbl.slab] layers` | `{ thickness, state, parts }` from x = 0; `parts` cuts a layer into equal layers |
| `[lbl.slab] walls` | two walls `{ temperature, emissivity }` (default 0 K, 1) |
| `[lbl.slab] solver` | `exact` (black walls only), `monte-carlo` or `both` (default) |
| `[lbl.slab] monte_carlo`, `[lbl.box] monte_carlo` | `bundles` (default 10⁶), `batches` for the standard errors (default 32), `seed` |
| `[lbl.box] size`, `cells` | side lengths and cells per direction |
| `[lbl.box] state`, `zones` | the state of every cell, and boxes `{ min, max, state }` of other states (later zones over earlier ones; a cell belongs to a zone by its centre) |
| `[lbl.box] walls` | six walls x−, x+, y−, y+, z−, z+: `{ temperature, emissivity }` or `{ mirror = true }` |
| `[lbl.slab] fsck` | also solve the slab with FSCK and compare it with the exact slab: `points` (even, default 32), `split` of the two Gauss–Legendre panels in g (default 0.9), `reference` state (default: that of the hottest layer), `t0` (default: its temperature) |
| `[lbl.slab] slw` | also solve the slab with the rank-correlated SLW model and compare it with the exact slab: `gases` (default 10, plus the transparent gas), `cross_sections` (smallest and largest supplemental cross section in m²/mol, default `[1e-5, 100.0]`), `reference`, `t0` as for `fsck`, `convergence` (numbers of gases solved as well, into `slw_convergence.csv`) |
| `[lbl.kdist] points`, `split`, `planck_temperatures` | k-distributions k(T_p, φ; g) of every state into `kdist.csv`; empty `planck_temperatures`: each state at its own temperature |
| `[lbl.albdf] cross_sections`, `planck_temperatures` | the ALBDF F(C; φ, T_b) of every state into `albdf.csv`: `{ min, max, count }` cross sections (m²/mol) evenly spaced in the logarithm; empty `planck_temperatures`: each state at its own temperature |
| `[[lbl.table]]` | an FSCK or SLW look-up table into a JSON file, and with `[lbl.slab]` the slab solved with it: `model` (`fsck` or `slw`), `points`, `split` (fsck, as in `[lbl.slab] fsck`), `gases`, `cross_sections` (slw), `reference` state (its pressure is the table's), `t0` (default: its temperature), `temperatures` (K, increasing), `fractions` (`{ species = [...] }`, increasing, one axis per species of the lines), `file` (default `<model>_table.json`); at most 20 000 states |
| `[lbl.wsgg] temperatures`, `pressure`, `mole_fractions` | the states of the WSGG fit; the pressure path is that of the sum of the mole fractions |
| `[lbl.wsgg] paths` | `{ min, max, count }`: pressure paths p_a L (m·atm) evenly spaced in the logarithm |
| `[lbl.wsgg] gases`, `order`, `t_ref` | grey gases (default 4), polynomial order of a_j(T) (default 4), its reference temperature (default 1200 K) |

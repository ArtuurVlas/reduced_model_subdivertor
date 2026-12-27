# Temperature groups with Shakhov instead of ES-BGK in the cold group (2026-12-27)

A test variant. No default was changed, nothing in `collisions/` was touched, nothing was tuned. Settings were fixed beforehand and are the same for both variants; every case that was run is listed.

<ADVICE>

## 1. What the variant is, checked in the code

`groups.solve(..., prandtl=2/3, es=False)`; the default is `es=True` (ES-BGK).

- `es` and `prandtl` reach only the solution of **group 0** (gas around the temperature of the coldest wall; everything a wall sends back). With `es=False` its collisions with itself follow Shakhov's model with the density, velocity, temperature and heat flux **of group 0 alone**, not of all the gas. So the variant does what it says.
- What the hot groups bring into group 0 (their products after collisions) is the same in both variants.
- **The hot groups do not change.** Between groups the products go where the Boltzmann equation sends them; within a hot group they are a Gaussian that keeps the right shares of stress and heat flux (Prandtl number 2/3). That does not depend on `es`.
- Without hot gas (nothing above 1.41 times the coldest wall) there is only group 0, and `groups.solve` *is* `dvm.solve` with Shakhov or ES-BGK. For those cases (marked * in the table) the columns of the two one-gas models are used.

## 2. How it was run

- Published cases: both rounds, through `benchmarks.py`, on two meshes. Cross section of the published gas in all groups (`molecules` in `published/common.py`; real D2 would add an error of its own of 0.1-0.4 %).
- Hot walls: for the groups a wall always sends back cold gas, so a hot wall is a row of open gates with an inflow of the wall's temperature. Check with one gas (ES-BGK): the same heat and force as with a real wall (solid hot bar, 1.13199 against 1.13199).
  **Changed after the first results:** heat and force of the hot bar and the hot bottom are now counted from the molecules that pass the gates. At first they were taken from the cells next to the wall, as for the other models. That gave -32 and -26 % for the bar at Kn 0.2 on two meshes; at the gates it is -3.5 %. The groups have a flat source in each cell, so their heat flux *next to a hot wall* is poor on these meshes. For ES-BGK both ways agree (-3.5 at the gates; -4.5, -3.8 % from the cells on two meshes). It hit both variants alike.
- Gas beam box: the reviewer's particle simulation (cold gas at 300 K, a beam of hot *gas* at 8 or 3 times the temperature; Maxwell molecules, statistical error 0.03-0.05 %, cells and steps 0.06-0.15 %), script `gas_beam_box.py`.
- Real D2: the 11 cases of the model comparison, 8 of them with whole fields, and 3 with gas set free below the gates, against our own particle simulation. That simulation pumps 0.4-1.6 % too little because of its cells (`2026-12-25-model-comparison.md`, corrections), so differences below about 0.5 % do not rank anything.

## 3. Both variants side by side

Difference from the reference in %. "rms" is a spread and has no sign. In brackets: change from the coarser to the finer mesh. "nearer": which one is closer to the reference; "same" when they differ by 0.1 or less. * no hot gas, so this is the one-gas model of the cold group.

<TABLE>

<COUNT>

## 4. The gas beam box, all versions (rms of density / temperature in %, 40 x 40 cells)

| Beam, Kn | one gas: ES-BGK | one gas: Shakhov | one hot group: ES-BGK | Shakhov | ratio 2: ES-BGK | Shakhov | ratio 1.41: ES-BGK | Shakhov |
|---|---|---|---|---|---|---|---|---|
<BEAM>

- As one gas Shakhov is the worse of the two with hot gas, as expected (up to 1.1 % negative molecules). With groups that is gone: at most 0.02 % negative, and the two variants are the same within 0.1 %.
- What is left at low Kn comes from the width of the groups (ratio 1.41 halves it), not from the model of the cold group.

## 5. Does it find a solution?

<STURDY>

## 6. Time

The same within the noise: real D2 with whole fields, 8 cases, <TIME>.

## 7. Files

`docs/research/reference_checks/`: `groups_shakhov.py` (prints the table; `collect`, `sturdy`), `groups_shakhov.jsonl` (real D2), `groups_shakhov_runs.jsonl` (all other single runs, with failures), `groups_shakhov_sturdy.jsonl`, `gas_beam_box.py`, `published2/hot_walls_groups.py`, `published2/results/overview.jsonl` (published cases).
To run it again: `python3 docs/research/reference_checks/benchmarks.py --models groups "groups Shakhov"`.

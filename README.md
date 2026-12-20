# smogcast-ccp — SmogCast, CC425 PDC CCP-1 (Fall 2026)

Parallel smog-dispersion forecaster for a 120 km × 120 km region around Lahore.
This repository holds the team's work for all three CCP phases.

## Phase 1 — serial baseline (A1.3)

`phase1/smogcast.cpp` is the verified serial C++17 baseline: a 2D advection–diffusion–decay
model of PM2.5 on a 5-point stencil with first-order upwind advection, double buffering and a
halo of width 1. Every simulated hour it computes district means and maxima, population-weighted
exposure, threshold counts (150 and 250 µg/m³), the top-20 hotspots and a 1 km exceedance map.

### Build
```
g++ -O3 -march=native -ffp-contract=off -std=c++17 phase1/smogcast.cpp -o smogcast
```

### Run
```
mkdir out
./smogcast S 1 out            # checksum = 1.899267931916786e+06
./smogcast S 1 out decay      # decay test vs exact solution
./smogcast S 1 out diffuse    # mass conservation and spread test
./smogcast M 16 out           # tier M, 16 ensemble members (~36 s on 4-core Xeon)
```
Usage: `./smogcast <S|M|L|XL> <members> [outdir] [test]`. With no arguments it runs tier S with 1 member.

### Outputs
`stats_<tier>_<M>.csv`, `hotspots_<tier>_<M>.csv`, `exceed1km_<tier>_<M>.bin`
(float32, 48 h × 2 thresholds × 120 × 120).

### Input data
The program generates its own deterministic synthetic dataset (fixed seeds): traffic and road
emissions, 40 kiln/industry points, a 9-district mask, a population grid, hourly perturbed winds
per ensemble member, and a time-varying crop-burning inflow at the eastern boundary.

### Other files
- `phase1/stream.c` — memory-bandwidth probe used in A1.4
  (`gcc -O3 -march=native -fopenmp phase1/stream.c -o stream; OMP_NUM_THREADS=4 ./stream 100000000 10`)
- `phase1/export_dataset.cpp` — exports the synthetic input dataset as CSV (see Dataset)
- `phase1/m16.log` — five timed runs of tier M with 16 members

## Dataset (`data/`)
The model has no external input files: `smogcast.cpp` generates a deterministic synthetic
dataset (fixed seeds) each time it runs. For inspection in Excel, the tier S (1 km, 120 × 120)
inputs are exported as CSV in `data/`. They were written by `phase1/export_dataset.cpp`, which
`#include`s `smogcast.cpp` and calls its own generator functions, so every value is bit-for-bit what
the simulation uses (checked by re-reading all 734,400 rows; 0 mismatches).

| File | Rows | Columns |
|------|------|---------|
| `emissions_S.csv` | 14,400 | cell_i, cell_j, x_km, y_km, emission_ug_m3_s (traffic, 2 road corridors, 40 kilns) |
| `population_S.csv` | 14,400 | cell_i, cell_j, x_km, y_km, population_per_km2 |
| `districts_S.csv` | 14,400 | cell_i, cell_j, x_km, y_km, district (1–9) |
| `winds_S_member0.csv` | 691,200 | member, hour (1–48), cell_i, cell_j, u_m_s, v_m_s |
| `boundary_inflow_S.csv` | 5,760 | hour_start (0–47), cell_j, y_km, inflow_ug_m3 (eastern-boundary crop-burning inflow) |
| `stats_S_1.csv` | 432 | sample output: member, hour, district, mean, max, popexp, cnt150, cnt250 |
| `hotspots_S_1.csv` | 960 | sample output: member, hour, rank, cell_i, cell_j, value |

`cell_i` runs west→east and `cell_j` south→north (0-based); x_km, y_km are cell centres. Winds are
exported for ensemble member 0 only, so the file stays under Excel's 1,048,576-row limit; other
members differ only by a deterministic perturbation and can be exported with
`./export_dataset S <member> data`. The inflow varies continuously within each hour; the file
gives its value at the start of each hour. The two sample outputs come from `./smogcast S 1 data`.

Regenerate:
```
g++ -O3 -march=native -ffp-contract=off -std=c++17 phase1/export_dataset.cpp -o export_dataset
./export_dataset S 0 data
```

## Team and contributions
See `CONTRIBUTIONS.md`.

## AI assistance
Parts of the Phase 1 code and report were drafted with the help of Claude (Anthropic) and were
reviewed, run and verified by the team.

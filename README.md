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
- `phase1/m16.log` — five timed runs of tier M with 16 members

## Team and contributions
See `CONTRIBUTIONS.md`.

## AI assistance
Parts of the Phase 1 code and report were drafted with the help of Claude (Anthropic) and were
reviewed, run and verified by the team.

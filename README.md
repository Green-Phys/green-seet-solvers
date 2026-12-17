# green-seet-solvers

[![GitHub license](https://img.shields.io/github/license/Green-Phys/green-seet-solvers?cacheSeconds=3600&color=informational&label=License)](./LICENSE.TXT)
[![C++](https://img.shields.io/badge/C%2B%2B-17-blue)](https://en.cppreference.com/w/cpp/compiler_support/17)

![build](https://github.com/Green-Phys/green-seet-solvers/actions/workflows/test.yaml/badge.svg)
[![codecov](https://codecov.io/gh/Green-Phys/green-seet-solvers/graph/badge.svg)](https://codecov.io/gh/Green-Phys/green-seet-solvers)

Exact-diagonalization (ED) impurity solver for the [Green](https://www.green-phys.org)
Self-Energy Embedding Theory (SEET) workflow.

It builds a single command-line program, **`ed_solver`**, that solves a
single-impurity Anderson model (SIAM): it reads the impurity + bath model and a
Matsubara frequency grid from HDF5, diagonalizes the Hamiltonian sector by
sector, and writes the impurity Green's function (and, optionally, the
self-energy) back to HDF5. In a SEET calculation the embedding driver
(e.g. `green-mbpt`) calls this binary once per impurity problem.

## How it works

`ed_solver` runs in two phases (see `seet_ed_solver.cpp`):

1. **Ground-state sector pruning** — a cheap `NEV=1` diagonalization of every
   `(n↑, n↓)` symmetry sector to find which sectors survive the Boltzmann
   cutoff. Controlled by `prune.NCV`.
2. **Production diagonalization** — the surviving sectors are re-diagonalized for
   `solver.NEV` eigenpairs each, and the Green's function / self-energy are
   assembled from them.

The eigenproblems are solved by the header-only
[cpp-arnoldi](https://github.com/Q-solvers/cpp-arnoldi) Arnoldi/Lanczos solver,
pulled in transitively through [EDLib](https://github.com/Green-Phys/EDLib).

## Dependencies

| Dependency | How it's obtained |
|------------|-------------------|
| C++17 compiler, CMake ≥ 3.18 | system |
| Eigen3, BLAS, LAPACK, HDF5 | system (e.g. via spack) |
| MPI | system, optional (`-DUSE_MPI=ON`) |
| [EDLib](https://github.com/Green-Phys/EDLib) `@v3.0.0a-seet1` | `FetchContent` |
| [cpp-arnoldi](https://github.com/Q-solvers/cpp-arnoldi) `@v0.1.1a` | `FetchContent` (via EDLib) |
| [green-h5pp](https://github.com/Green-Phys/green-h5pp), [green-params](https://github.com/Green-Phys/green-params) | `FetchContent` (tracks `origin/main`) |

EDLib is pinned to the Green-Phys fork tag `v3.0.0a-seet1`, which carries a
`Storage::diag()` `nconv` clamp, and in turn pins cpp-arnoldi `v0.1.1a`. Together
they fix a heap-overflow that could crash the pruning phase when a sector failed
to converge within the iteration cap.

## Building

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
cmake --install build --prefix <install-dir>   # installs bin/ed_solver
```

Useful options:

| Option | Default | Meaning |
|--------|---------|---------|
| `USE_MPI` | `OFF` | Build with MPI (`MPI_Init`/`Finalize` in `ed_solver`). |
| `Build_Tests` | `OFF` | Build and register the ctest suite. |

## Usage

Print the full parameter help:

```sh
./build/ed_solver --help
```

Example invocation (NiO-style impurity, 2 impurity orbitals in an 8-site model):

```sh
ed_solver \
  --INPUT_FILE=ed.0.input.h5 --OUTPUT_FILE=out.h5 \
  --NSITES=8 --NSPINS=2 --siam.NORBITALS=2 \
  --solver.SECTOR=false --solver.NEV=8 --solver.NCV=20 \
  --lanc.BETA=100.0 \
  --FREQ_FILE=1e4.h5 --FREQ_PATH=/fermi/ngrid
```

## Parameters

Most-used:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `INPUT_FILE` | `input.h5` | HDF5 file with the SIAM model data. |
| `OUTPUT_FILE` | `sim.h5` | HDF5 file to write results into. |
| `NSITES` | `4` | Total number of orbitals (impurity + bath). |
| `NSPINS` | `2` | Number of electron spins (must be 2). |
| `siam.NORBITALS` | `1` | Number of impurity orbitals. |
| `solver.NEV` | `2` | Eigenpairs per surviving sector (production diag). |
| `solver.NCV` | `0` | Arnoldi/Lanczos vectors; `0` = auto (`2*NEV+3`). |
| `solver.SECTOR` | `false` | If `true`, skip the pruning sweep and diagonalize all sectors; otherwise the sweep selects the sectors that survive the Boltzmann cutoff. |
| `prune.NCV` | `7` | Arnoldi vectors for the `NEV=1` ground-state pruning sweep; `0` = auto. |

Spectral / frequency grid:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `lanc.BETA` | `10.0` | Inverse temperature. |
| `lanc.NOMEGA` | `32` | Number of real-frequency points; used only with `REAL_FREQ=true`. The Matsubara grid comes from `FREQ_FILE`. |
| `lanc.BOLTZMANN_CUTOFF` | `1e-12` | Sector Boltzmann-weight cutoff. |
| `lanc.NLANC` | `100` | Lanczos iterations for spectral functions. |
| `lanc.EMIN` / `lanc.EMAX` | `-3.0` / `3.0` | Real-frequency bounds; used only with `REAL_FREQ=true`. |
| `COMPUTE_SIGMA` | `true` | Also compute the self-energy. |
| `REAL_FREQ` | `false` | Also evaluate the Green's function on a real-frequency grid. |
| `FREQ_FILE` | `1e5_112.hdf5` | HDF5 file with the sparse Matsubara index grid. |
| `FREQ_PATH` | `fermi/wsample` | Path inside `FREQ_FILE` to the index grid. |

Storage: leave `storage.EIGENVALUES_ONLY` at `false`. The Green's function needs
the eigenvectors, so `ed_solver` stops with an error if it is `true`.
`storage.MAX_DIM`, `storage.MAX_SIZE` and `storage.ORBITAL_NUMBER` are deprecated:
they are still accepted, so existing input decks keep working, but `ed_solver`
ignores them because the spin-resolved storage it uses sizes itself.

### Legacy parameter aliases

Older input decks used `arpack.*`-style names. These still work as aliases and
map to the current names (if both are given, the last one on the command line
wins):

| Legacy alias | Current name |
|--------------|--------------|
| `arpack.SECTOR` | `solver.SECTOR` |
| `arpack.NEV` | `solver.NEV` |
| `arpack.NCV` | `solver.NCV` |
| `single.NCV` | `prune.NCV` |

`single.NEV` has been removed (the pruning sweep always uses `NEV=1`).

## Tests

```sh
cmake -S . -B build -DBuild_Tests=ON
cmake --build build -j
ctest --test-dir build --output-on-failure
```

The suite covers parameter naming/aliases and an end-to-end solve that checks the
`OUTPUT_FILE` contents.

## Citation

If you publish results obtained with `ed_solver`, please cite:

- **Impurity solver:** EDLib, [Comput. Phys. Commun. 225, 128 (2018)](https://doi.org/10.1016/j.cpc.2017.12.016)

If you use it in a SEET calculation, please also cite:

- **SEET:** [New J. Phys. 19, 023047 (2017)](https://doi.org/10.1088/1367-2630/aa5d34)
- **The weak-coupling method you combine it with:**
  - GW: [Phys. Rev. B 96, 155106 (2017)](https://doi.org/10.1103/PhysRevB.96.155106)
  - GF2, molecules: [J. Chem. Phys. 143, 241102 (2015)](https://doi.org/10.1063/1.4938562)
  - GF2, periodic systems: [J. Chem. Theory Comput. 15, 229 (2019)](https://doi.org/10.1021/acs.jctc.8b00927)
- **Green/WeakCoupling**, if it runs the weak-coupling or embedding part:
  [Comput. Phys. Commun. 331, 110486 (2027)](https://doi.org/10.1016/j.cpc.2026.110486)

The GREEN citation policy is maintained in
[green-citations](https://github.com/Green-Phys/green-citations).

## License

MIT — see [LICENSE.TXT](LICENSE.TXT).

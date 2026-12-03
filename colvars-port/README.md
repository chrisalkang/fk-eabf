# FK-eABF Colvars port

This directory holds the Colvars/NAMD FK-eABF bias. The online applied field is a
direct, gridless Nadaraya--Watson force; there is no Poisson solver or runtime grid.

## Files

| File | Purpose |
|---|---|
| `colvarbias_fk.cpp`, `colvarbias_fk.h` | FK bias implementation |
| `fk-eabf-colvars.patch` | Patch (plain `git diff`) for Colvars master `0ee1bff0` (tested 2026-12-03) |
| `install_fk_into_namd.sh` | Idempotent NAMD integration and optional build helper |
| `online-validation/` | Numerical, source, history, and NAMD smoke-test helpers |
| `UPSTREAM_PATCH.md` | How to apply the patch, and notes for review |

## Upstream quick start

```bash
git clone https://github.com/Colvars/colvars.git
cd colvars
git checkout 0ee1bff034d3becd3436fbb5c726e765cc8aefde
git apply --index /path/to/fk-eabf-colvars.patch
git commit
make -C src -j
```

The FK sources build against Colvars 2026-07-27 and later (current master: C++17);
`install_fk_into_namd.sh` adapts them to 2026-05-22 to 2026-07-20 (C++11).

## Behavior

- Scalar geometric extended, external/TI, ordinary, and supported mixed-axis
  combinations follow the same Colvars force channels as eABF.
- As ABF outside its grid, FK applies no force (on any axis) and deposits nothing while
  an ordinary axis with both boundaries is outside them.
- Angular coordinates remain in native degrees; distances remain in native
  length units.
- `.czar.hist` output is explicitly framed and self-describing; `czar_integrate`
  uses its last complete frame.
- Run boundaries and restarts reproduce an uninterrupted run (refresh before the
  force, at most once per processed step; delayed tuples survive a re-evaluated step).
- Periodic axes get the per-slice zero-mean gauge (`zeroMeanPeriodic`, default on
  through 2D), which subtracts the mean of the applied field along each periodic
  loop; it does not make a multidimensional field conservative.
- Without `sigma0`, the base width is measured once over the unbiased
  `adaptiveSigmaStride` window and kept for the rest of the run.
- As in eABF, omitted `CZARestimator` resolves to `on` when at least one
  geometric non-external extended CV is present and to `off` otherwise.
  Explicit `on` or `off` always wins.

PLUMED FK reflects non-periodic fictitious coordinates at its domain, while Colvars
needs the explicit `reflectingLowerBoundary`/`reflectingUpperBoundary` flags; the bias
warns at startup for a non-periodic extended or external axis without both.

## Offline integration

Free energies are integrated by `czar_integrate` (`../src/czar_integrate.cpp`), outside Colvars: it reads
framed histories (last complete frame), honours `axis_estimator`, and batch mode reads `.czar` and
`.czar.hist` files as well as PLUMED `*czar_kernels_<step>.dat` snapshots.

License: LGPL-3.0-or-later, as for FK-eABF (see `../COPYING.LESSER`), which is compatible
with the LGPL-3.0 license of Colvars.  Both source files carry the Colvars file header
and the FK-eABF license notice.  Method reference: Kang et al., J. Chem. Theory Comput.
2026, 22, 7313-7325, https://doi.org/10.1021/acs.jctc.6c00879.

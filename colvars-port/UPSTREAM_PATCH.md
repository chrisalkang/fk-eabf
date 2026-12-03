# Applying the FK-eABF patch to Colvars

`fk-eabf-colvars.patch` is a plain `git diff`, without author or commit message, against Colvars master commit
`0ee1bff034d3becd3436fbb5c726e765cc8aefde` (Colvars version `2026-12-03`, master of 2026-12-03).

## Patch contents

- `src/colvarbias_fk.{cpp,h}`: the `fk` bias, registered under that keyword.
- The NAMD object-list entry.
- The reference-manual section and the method citation (Kang et al., J. Chem. Theory Comput. 2026, 22,
  7313-7325, doi 10.1021/acs.jctc.6c00879).
- Three NAMD regression tests, run as the Colvars `run_tests.sh` runs them (a first run and a restart):
  - an extended distance, whose bias is also reloaded at history steps, in place and then, after `cv reset`, into a
    new instance: each history step and write index appears once, and the trajectory and state are compared;
  - two extended periodic dihedrals, the first run long enough (100 steps, narrow kernels) for the exploration force
    to be switched on; the restart (`test.restart.in`) computes the density scale of that force on several threads
    (`smp inner_loop`) and reproduces the serial references;
  - an extended dihedral with an ordinary distance whose total force arrives one step late, on atoms apart from
    those of the dihedral; the distance has boundaries, walls at them and `subtractAppliedForce`, and leaves its
    boundaries in the restart, where FK applies no force on either colvar.

  Their references come from a CPU-only NAMD build on four threads, the runner's default.
- A NAMD interface test, `010_lambda_dynamics_fk`: FK on the alchemical coordinate (`alchLambda`), after
  `009_lambda_dynamics`.
- The same three cases as library functional tests. They run without references: the test proxy applies no
  forces, so FK has nothing to compare there.
- A unit test, `tests/unittests/fk_input_errors.cpp` (registered in `tests/unittests/CMakeLists.txt`): 16 invalid
  configurations, each refused with its message, and the valid ones that differ from them in that keyword accepted.
- The entries of the test generator for these cases (`tests/build_tests.sh` with `tests/fk*.in`, not for LAMMPS;
  the NAMD distance case has its own template, which keeps the history output its reload test reads) and the
  removal of their output files in the NAMD runner.

No other Colvars source changes.

The FK source files carry the FK-eABF LGPL-3.0-or-later notice next to the Colvars file header.

## Apply and build

```bash
git clone https://github.com/Colvars/colvars.git
cd colvars
git checkout -b feature/fk-eabf 0ee1bff034d3becd3436fbb5c726e765cc8aefde
git apply --index /path/to/fk-eabf-colvars.patch
git commit

make -C src -j
```

If upstream has moved, commit the patch on `0ee1bff0` and rebase that commit, resolving the registration and
documentation context. The trajectory reference files contain the trailing
spaces that the Colvars test writer produces, so `git apply` reports whitespace warnings.

**On `e552ada`:**
- The patch applies with `git apply --exclude=tests/unittests/CMakeLists.txt`: that file has changed since, and
  without it the unit test is not built.
- Run NAMD's `make depends`: the FK `Make.depends` entries name `colvars_system.h`, which that version does
  not have.
- In the bias constructor, change `colvardeps(colvardeps::object_t::colvarbias, cvmodule_in)` to
  `colvardeps(cvmodule_in)`: Colvars has the object-typed constructor from 2026-07-27 on. `install_fk_into_namd.sh`
  makes this change itself when it installs into an older Colvars. The bias compiles against 2026-05-22 and 2026-07-20
  with the change, and against 2026-07-27, 2026-09-04, 2026-10-23 and master `0ee1bff0` without it.

**A limitation:** a bias-level `timeStepFactor` above 1 does not restart exactly at a step that is not a
multiple of it, because Colvars activates the bias on the first step of a new process whatever the step (a
stock `harmonic` bias behaves the same). Restart such runs at a multiple of the factor; the manual says so too.

## Checking a build

- `tests/run_tests.sh` with `COLVARS_SRC` (a patched checkout) and `NAMD_BIN` runs the mini-MD harness and the
  three NAMD tests, compared with their references at 1e-6 relative, as the Colvars `run_tests.sh` does.
- CPU builds reproduce the references at that tolerance. Runs on several threads differ from each other in the last
  digits, and the log names the thread count.
- CUDA builds differ by up to about 1e-4 relative on a few near-zero numbers, so they are not expected to match.
- Without the upstream `spiff` helper, `online-validation/mdharness/spifflike.py` compares outputs the same way
  (`spiff -r 1e-6`).

## Notes for review

- **Force handling is per axis, as in conventional eABF:** geometric, external/TI, ordinary and mixed
  combinations are accepted. NAMD exposes only one global `alchLambda` derivative.
- **Other biases on an ordinary colvar:** where the total force arrives one step late (NAMD), FK removes its own
  force from it. As ABF outside its grid, FK applies no force and deposits nothing while an ordinary colvar with both
  boundaries is outside them, so walls at the boundaries are not learned. Another bias acting where FK samples
  needs `subtractAppliedForce on`, or FK learns and cancels it; a note at start-up says so where the keyword is off.
- **Units:** angles stay in Colvars degrees and distances in native length units.
- **`updateBias`:** defaults to `on`. Turning it off stops deposition but still replays an exact frozen field
  loaded from the state.
- **`CZARestimator`:** as in conventional eABF, an omitted value resolves to `on` when at least one restrained
  geometric extended CV is present, and to `off` otherwise. An explicit `on` or `off` wins.
- **The applied field:** a direct gridless Nadaraya–Watson regression over a frozen kernel snapshot. It is
  frozen in time between refreshes; it is not constant in CV space, and not assumed curl-free. No online Poisson
  projection is done.
- **Restarts:** they serialize the live, estimator and frozen pools, plus any pending delayed state. Restart
  output does not need to coincide with `refreshStride`.
- **CZAR files:** `.czar` is the current snapshot; `.czar.hist` holds explicit frames.
- **Adaptive width:** without `sigma0`, the base width is the colvar's standard deviation over the unbiased
  `adaptiveSigmaStride` window, kept for the rest of the run.
- **Warnings:** `maxForce` capping the applied force on more than 1% of the axis-steps is reported once in the
  log, as for `muxClamp`.

## Offline integration

Integration is outside this patch. The FK-eABF `czar_integrate` tool reads framed histories and applies the
density correction only to geometric CZAR axes; no online grid or Poisson solve is added to Colvars.

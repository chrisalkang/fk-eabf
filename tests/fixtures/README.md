# Test fixtures

The first three files are states written by the FK build of 2026-10-23, before the periodic width limit, with kernels
wider than the limit allows. The suite restarts them with the current code, which must clamp the widths and continue.

- `plumed_wide_20261023.state.dat`: PLUMED `FKERNELABF`, the 2D periodic `pesmd` test surface of
  `run_tests.sh`, `KAPPA=200,200 SIGMA=0.9,0.9 SIGMA_MIN=0.1,0.1 NO_SILVERMAN BIASFACTOR=4 SEED=4242`,
  20,000 steps. Estimator kernels reach 1.0156 rad, against a limit of π/4. `pesmd` starts at step 0, so the suite
  restarts a copy whose step header reads 0.
- `colvars_wide_20261023.state` and `.state.eng`: Colvars `fk`, `colvars-port/online-validation/mdharness/cfg/phi_wide.in`
  (`sigma0 60` degrees), 20,000 steps, saved by `fkmd ... save 20000 <file> txt` at 300 K. Widths of 60 degrees,
  against a limit of 45. Its fingerprint is of an older form, which the current code refuses; the suite also
  restarts a copy with the current fingerprint in its place, which must be refused for its widths.

`plumed_libstdcxx_20261124.state.dat`: PLUMED `FKERNELABF`, the state of the driver test's first 300 steps
(`run_tests.sh`, `drv` with `trajA.xyz`; the suite's own `driver/half/fk.state.dat`), written on Linux (GCC 13.3,
libstdc++) with PLUMED 2.10.0. It is regenerated whenever a change alters that run (last: the end of the width warmup,
2026-11-24). The suite continues it and compares it
with its own continuous run: a build whose C++ library reads the generator state differently (libc++ before the lambda
noise had its own implementation) continues another noise stream.

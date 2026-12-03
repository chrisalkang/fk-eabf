# FK-eABF

**Force-Kernel reformulation of Extended-System Adaptive Biasing Force** for free-energy calculations.

FK-eABF replaces the histogram-based mean-force accumulator of conventional eABF with a compressed
population of Gaussian kernels that store local running-mean forces. Biasing forces are recovered by
Nadaraya–Watson regression, giving smooth estimates from the earliest stages of a simulation without a
minimum-count threshold. The same kernel population also defines an auxiliary exploration force, which
fades as the sampled density flattens and needs no prior knowledge of barrier heights. Free energies come from the CZAR
estimator, accumulated in a separate kernel pool.

## Contents

```
src/forcekernel.cpp        PLUMED bias action FKERNELABF (GROMACS, LAMMPS, ... through PLUMED)
src/czar_integrate.cpp     standalone post-processing: CZAR kernel files -> free energies
colvars-port/              Colvars bias `fk` (NAMD and other Colvars engines): patch for
                           Colvars master 0ee1bff0, the sources, installer and validation harness
tests/                     regression suite (tests/run_tests.sh)
FK_EABF_INPUTS_AND_SETTINGS.md   every option of both front ends, with example inputs
FK_eABF_GOTCHAS_AND_TIPS.md      failure modes, diagnosis and recommended settings
CHANGELOG.md
```

## Build

Requirements: a C++11 compiler with OpenMP, PLUMED 2.9 or 2.10 (for `plumed mklib`; the 2.11 development
version works too), and Python 3 with NumPy for the tests.

```bash
./build.sh                                  # build/forcekernel.so and build/czar_integrate
PLUMED=/path/to/bin/plumed BUILD_DIR=out ./build.sh
```

Build `forcekernel.so` with the same PLUMED installation that runs the simulation: `PATH`,
`LD_LIBRARY_PATH` and `PLUMED_KERNEL` should all point at it. A module built against one PLUMED
version fails to load under another, with an undefined-symbol error. `czar_integrate` has no PLUMED
dependency; without OpenMP it still builds and runs on one thread.

For NAMD/Colvars, apply `colvars-port/fk-eabf-colvars.patch` to Colvars (see
[colvars-port/README.md](colvars-port/README.md) and `colvars-port/install_fk_into_namd.sh`).

## Use

PLUMED:

```
LOAD FILE=/path/to/build/forcekernel.so
fk: FKERNELABF ARG=phi,psi KAPPA=500,500 SIGMA=0.17,0.17 SIGMA_MIN=0.0705,0.0705 BIASFACTOR=10 CZARSTRIDE=250000
```

The run writes CZAR kernel snapshots `fk.czar_kernels_<step>.dat`. Integrate one, or every snapshot
in a directory:

```bash
build/czar_integrate -i fk.czar_kernels_01000000.dat -o pmf.dat
build/czar_integrate -d run_directory -o FEL_snapshots
```

The integration follows the ABF/eABF integrator of Colvars up to 2026-05-22 (the version in NAMD 3.0.2; later
Colvars versions integrate differently, see the gotchas):
- **1D:** a running sum.
- **2D and 3D:** the Poisson solve, restricted to the sampled domain.
- **Above 3D:** a network potential fitted to the kernel forces, written as one-, two- and up to
  three-axis Boltzmann marginals. `--method nn` uses the network in 2D and 3D too (not the default); it does
  not smooth the gradient over the kernel width as the grid route does, so use it when σ is coarse against
  the free-energy features.

`czar_integrate --help` lists the options and exit statuses. Colvars writes `.czar` and `.czar.hist`
files, which `czar_integrate` reads the same way.

Set both kernel widths, `SIGMA` and `SIGMA_MIN` (Colvars: `sigma0`, `sigmaMin`), for every run. `SIGMA_MIN` is
optional, as in OPES, but never leave it to Silverman with three or more CVs: the results stay correct, but the
kernel pools keep growing and the run slows down and converges more slowly. See [FK_EABF_INPUTS_AND_SETTINGS.md](FK_EABF_INPUTS_AND_SETTINGS.md) for every option and
[FK_eABF_GOTCHAS_AND_TIPS.md](FK_eABF_GOTCHAS_AND_TIPS.md) for diagnosis.

## Tests

```bash
tests/run_tests.sh --quick        # skips the two long 2D PLUMED runs and the harness exactness run
tests/run_tests.sh                # everything available; COLVARS_SRC and NAMD_BIN enable more
```

See [tests/README.md](tests/README.md).

## Reference

Kang C., Verma R., Sonpal A., Shoji A., Chipot C., Pfaendtner J.
*A Force-Kernel Reformulation of the Extended-System Adaptive Biasing Force for Free-Energy
Calculations.* J. Chem. Theory Comput. **2026**, 22 (14), 7313-7325.
https://doi.org/10.1021/acs.jctc.6c00879

The ≤3D integration is that of Colvars: Hénin, J. Chem. Theory Comput. 2021, 17, 6789.

## License

FK-eABF is free software, distributed under the GNU Lesser General Public License, version 3 or (at
your option) any later version (LGPL-3.0-or-later). See `COPYING.LESSER` for the LGPL and `COPYING`
for the GNU General Public License it builds on. The Colvars port in `colvars-port/` is distributed
under the same terms, which are compatible with the LGPL-3.0 license of Colvars.

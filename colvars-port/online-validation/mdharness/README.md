# Deterministic mini-MD harness for colvarbias_fk

`fkmd.cpp` is a small Colvars proxy plus a Langevin engine (two mobile atoms: one on a
torsional well, one on a radial double well) that reproduces the parts of the NAMD
contract FK depends on: total forces from the previous Colvars call, impulse-style
multiple time stepping, a new `run` statement re-evaluating its first step with
`simulation_continuing()`, and a restarted process starting at `step_relative() == 0`.
It is CPU-only and bit-reproducible, so it can compare trajectories and FK state
bitwise -- which the CUDA NAMD builds cannot.

The torsional well acts on the mobile atom 4, and the fixed atom 1 receives the reaction force
(`fsys[0]`). A real torsion acts on all four atoms, and Colvars' dihedral total force averages the
projections from atoms 1 and 4. Without the reaction force, any method that reads the dihedral's total
force (classic ABF, or FK on a non-extended dihedral) would see half the force and recover half the
profile. Atom 1 does not move.

Build against a Colvars tree that contains FK (upstream master `0ee1bff0` +
`../../fk-eabf-colvars.patch`):

```bash
./build.sh /path/to/colvars ./fkmd
```

Modes: `fkmd <config> <out.traj> cont N`, `split N1 N2` (two run statements),
`restart N1 N2 bin|txt` (new module from saved state), `save N file bin|txt` and
`load file bin|txt N2` (cross-binary restarts).  Env: `FKMD_TSF`, `FKMD_SEED`, `FKMD_T`, and
`FKMD_NAN_STEP` (the last atom's x is NaN for the Colvars call of that step: a non-finite sample).
Each Colvars call appends one line (step, colvar values, atom positions and applied
forces) to the trajectory; the module's log goes to `<out>.log`.

| check | command |
|---|---|
| run-boundary / restart exactness | `./run_exactness.sh ./fkmd outdir` |
| bitwise comparison of two complete runs (same steps, rows of one width, finite values; `--steps` requires each step of a range) | `python3 cmptraj.py a.traj b.traj label [tol] [--steps 0:2000]` |
| net winding of a periodic coordinate | `python3 winding.py run.traj` |
| delayed-axis force vs analytic system force | `python3 delayed_force_check.py run.colvars.state label` |
| FES vs analytic PMF (distance double well) | `python3 pmf_check.py FEL.dat 3` |
| token-wise numeric diff (like `spiff -r`) | `python3 spifflike.py a b 1e-6` |

`cfg/` holds the scenarios: 1D periodic (`phi`), 1D bounded distance (`dist`,
`dist_thermostat`), 2D mixed with a delayed ordinary axis (`mixed`), dense variants for
cost and nlist coverage, cap/floor conflicts (`capfloor`, `broad2`), the delayed-seed
refresh case (`seedref`), and `*_zmoff` variants with the gauge off.  `ord` is FK on an
ordinary axis alone (no spring, so κ cannot reveal a temperature change); `phi_wide`
asks for 60-degree kernels (capped at 45, the periodic width limit); `phi_alias` keeps
168 kernels at 25 degrees, three cells on the periodic axis, where the neighbour-list
stencil wraps onto itself; `ord_zmoff` is `ord` with `zeroMeanPeriodic off`.  `d6` is a 6D case whose pool passes 100k kernels in 400k steps: a
scaling check (time per step should stay roughly flat as the pool grows) and the bitwise check
for the large-pool k-d tree.

`build.sh` also builds `fkprobe` next to `fkmd`.  It loads a state written by
`fkmd ... save` and calls FK's own (private) evaluation code, so it is compiled with
`-fno-access-control`:

| check | command | passes when |
|---|---|---|
| widest kernel against the antipode, and the jump of grad Z and of the exploration force there | `./fkprobe cfg/phi_wide.in state txt antipode` | every support ends at or before the antipode and no jump is found (the jump is compared with the same step half a width away on either side) |
| Z, ghat and grad Z over neighbour lists built at two points within the skin, over 2000 points | `./fkprobe cfg/phi_alias.in state txt nlist-order` | the sums are bitwise identical; it reports "not tested" unless the dense cell list is in use and a periodic axis has at most 2 x reach cells |

`FKMD_T_SPLIT=T2` makes `split` set the target temperature to T2 before its second run
statement, as NAMD does after `langevinTemp`; FK must stop with an error there.

A restart in this harness is not bitwise: Colvars restores the extended coordinate
about 1e-14 off (in text and binary alike), so the restarted run differs by ~1e-12 from
its first step, which is why `run_exactness.sh` compares restarts at 1e-9.

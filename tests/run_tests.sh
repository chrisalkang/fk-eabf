#!/usr/bin/env bash
# FK-eABF regression suite.  usage: tests/run_tests.sh [--quick]
#
# Sections: czar_integrate (always), PLUMED action (if $PLUMED is found), Colvars source audit (always) and mini-MD
# harness (if $COLVARS_SRC is set), NAMD library tests (if $NAMD_BIN and $COLVARS_SRC are set).  See tests/README.md.
# Checks compare with exact answers within tolerances, so they pass on any machine and compiler.  Nothing is written
# into this repository: outputs go to $TEST_OUT, or to a new temporary directory.
set -u
ulimit -c 0 2> /dev/null   # an expected PLUMED error aborts; no core files
HERE=$(cd "$(dirname "$0")" && pwd); REPO=$(cd "$HERE/.." && pwd)
QUICK=0; [ "${1:-}" = "--quick" ] && QUICK=1
unset FKMD_T FKMD_T_SPLIT FKMD_TSF FKMD_SEED FKMD_NAN_STEP   # the harness reads these; the tests set them explicitly
CXX=${CXX:-g++}; PYTHON=${PYTHON:-python3}; PLUMED=${PLUMED:-plumed}
CZAR_SRC=${CZAR_SRC:-$REPO/src/czar_integrate.cpp}; FK_SRC=${FK_SRC:-$REPO/src/forcekernel.cpp}
OUT=${TEST_OUT:-$(mktemp -d "${TMPDIR:-/tmp}/fk-tests.XXXXXX")}; mkdir -p "$OUT"
LIB="$HERE/lib/fktest.py"; export PYTHONDONTWRITEBYTECODE=1   # no __pycache__ in the repository
TO=""; command -v timeout > /dev/null 2>&1 && TO="timeout 60"
NPASS=0; NFAIL=0; NSKIP=0; FAILED=""
pass() { echo "PASS  $1${2:+  ($2)}"; NPASS=$((NPASS + 1)); }
fail() { echo "FAIL  $1${2:+  ($2)}"; NFAIL=$((NFAIL + 1)); FAILED="$FAILED $1"; }
skip() { echo "SKIP  $1${2:+  ($2)}"; NSKIP=$((NSKIP + 1)); }
# check NAME CMD...: run a fktest.py check; its message becomes the detail
check() { local name=$1; shift; local msg rc; msg=$("$@" 2>&1); rc=$?
          msg=$(echo "$msg" | tail -1 | sed 's/^PASS //; s/^FAIL //'); if [ $rc = 0 ]; then pass "$name" "$msg"; else fail "$name" "$msg"; fi; }
# expect_exit NAME CODE CMD...: the command must exit with CODE
expect_exit() { local name=$1 code=$2; shift 2; "$@" > "$OUT/last.log" 2>&1; local rc=$?
                if [ $rc = "$code" ]; then pass "$name" "exit $rc"; else fail "$name" "exit $rc, expected $code; see $OUT/last.log"; fi; }
section() { echo; echo "== $1"; }
T0=$(date +%s)
echo "FK-eABF tests: repository $REPO; output $OUT$([ $QUICK = 1 ] && echo '; quick mode')"
if ! "$PYTHON" -c "import numpy" 2>/dev/null; then echo "FATAL: $PYTHON with numpy is required"; exit 2; fi

# ---------------------------------------------------------------------------------------------- czar_integrate
section "czar_integrate ($CZAR_SRC)"
C="$OUT/czar"; mkdir -p "$C"; CZ="$C/czar_integrate"
# the build stamp names the source, so every log of a kept run says which source produced it
CZID="tests sha256:$("$PYTHON" -c 'import hashlib,sys; print(hashlib.sha256(open(sys.argv[1],"rb").read()).hexdigest()[:16])' "$CZAR_SRC")"
if $CXX -std=c++11 -O3 -fopenmp -DCZAR_BUILD_ID="\"$CZID\"" -o "$CZ" "$CZAR_SRC" -lm > "$C/build.log" 2>&1 ||
   $CXX -std=c++11 -O3 -DCZAR_BUILD_ID="\"$CZID\"" -o "$CZ" "$CZAR_SRC" -lm >> "$C/build.log" 2>&1; then
  pass "czar build" "$CXX, $(grep -c -i 'warning' "$C/build.log") warnings"
else
  fail "czar build" "see $C/build.log"; CZ=""
fi
if [ -n "$CZ" ]; then
  cd "$C"
  # analytic pools: exact CZAR-consistent forces, narrow kernels
  for p in 1d_flat 1d_restrained 1d_periodic 1d_ti 2d_periodic 2d_ti 3d_periodic; do
    "$PYTHON" "$LIB" pool $p $p.czar > /dev/null
    g=$("$PYTHON" "$LIB" grid $p)
    if "$CZ" -i $p.czar -o $p.dat -g $g > $p.log 2>&1; then check "analytic $p" "$PYTHON" "$LIB" check $p $p.dat
    else fail "analytic $p" "czar_integrate exit $?; see $C/$p.log"; fi
  done
  if "$CZ" -i 2d_ti.czar -o 2d_ti_flag.dat -g 61 --ti-dims 1 > 2d_ti_flag.log 2>&1; then
    check "analytic 2d_ti with --ti-dims 1" "$PYTHON" "$LIB" check 2d_ti 2d_ti_flag.dat
  else fail "analytic 2d_ti with --ti-dims 1" "czar_integrate exit $?; see $C/2d_ti_flag.log"; fi
  # --colvars-literal is the default route on a fully covered grid
  if "$CZ" -i 2d_periodic.czar -o literal.dat -g 63 --colvars-literal > literal.log 2>&1; then
    check "colvars-literal equals default (covered grid)" "$PYTHON" "$LIB" literal-equal 2d_periodic.dat literal.dat 1e-5
  else fail "colvars-literal equals default (covered grid)" "czar_integrate exit $?; see $C/literal.log"; fi
  # islands
  "$PYTHON" "$LIB" pool islands islands.czar > /dev/null
  "$CZ" -i islands.czar -o isl_default.dat -g 41 > /dev/null 2>&1; "$CZ" -i islands.czar -o isl_all.dat -g 41 --all-components > /dev/null 2>&1
  check "islands: largest by default, all with --all-components" "$PYTHON" "$LIB" islands isl_default.dat isl_all.dat
  # heavy kernels must not join two runs that never crossed through the tails across their gap
  "$PYTHON" "$LIB" pool gap gap.czar > /dev/null
  if "$CZ" -i gap.czar -o gap.dat > gap.log 2>&1; then check "gap: heavy kernels do not join separate runs" "$PYTHON" "$LIB" gap-check gap.dat
  else fail "gap: heavy kernels do not join separate runs" "czar_integrate exit $?; see $C/gap.log"; fi
  # a truncated kernel file is refused (exit 1, nothing written) and used with --allow-partial
  head -n $(( $(wc -l < 2d_periodic.czar) * 6 / 10 )) 2d_periodic.czar > trunc.czar
  "$CZ" -i trunc.czar -o trunc.dat -g 63 > trunc.log 2>&1; rc=$?
  if [ $rc = 1 ] && [ ! -e trunc.dat ] && "$CZ" -i trunc.czar -o trunc_ok.dat -g 63 --allow-partial > trunc_ok.log 2>&1; then
    pass "truncated kernel file refused" "exit 1, nothing written; accepted with --allow-partial"
  else fail "truncated kernel file refused" "exit $rc; see $C/trunc.log"; fi
  # so is a damaged kernel line (a negative width, a last line cut short) under a matching nkernels count
  sed '$s/[^ ]*$/-0.05/' 1d_flat.czar > badrow.czar; sed '$s/ [^ ]*$//' 1d_flat.czar > cutrow.czar
  for f in badrow cutrow; do
    "$CZ" -i $f.czar -o $f.dat -g 121 > $f.log 2>&1; rc=$?
    if [ $rc = 1 ] && [ ! -e $f.dat ] && "$CZ" -i $f.czar -o ${f}_ok.dat -g 121 --allow-partial > ${f}_ok.log 2>&1; then
      pass "damaged kernel line refused: $f" "exit 1, nothing written; accepted with --allow-partial"
    else fail "damaged kernel line refused: $f" "exit $rc; see $C/$f.log"; fi
  done
  # a file with kT 0 (Colvars without a thermostat) needs -t: refused without it, and with it the free energy of the
  # file with that kT, alone and in batch mode
  sed 's/^kT 1$/kT 0/' 1d_flat.czar > kt0.czar; rm -rf kt0 kt1; mkdir -p kt0 kt1
  cp kt0.czar kt0/fk.czar_kernels_00001000.dat; cp 1d_flat.czar kt1/fk.czar_kernels_00001000.dat
  "$CZ" -i 1d_flat.czar -o kt1.dat -g 121 > kt1.log 2>&1; "$CZ" kt1/out -d kt1 -g 121 > kt1b.log 2>&1
  "$CZ" -i kt0.czar -o kt0.dat -g 121 > kt0.log 2>&1; r0=$?
  "$CZ" -i kt0.czar -o kt0t.dat -g 121 -t 1 > kt0t.log 2>&1; r1=$?
  "$CZ" kt0/out -d kt0 -g 121 > kt0b.log 2>&1; r2=$?
  "$CZ" kt0/outt -d kt0 -g 121 -t 1 > kt0bt.log 2>&1; r3=$?
  if [ $r0 = 1 ] && [ ! -e kt0.dat ] && [ $r1 = 0 ] && cmp -s kt1.dat kt0t.dat && [ $r2 = 1 ] && [ $r3 = 0 ] &&
     cmp -s kt1/out/FEL_00001000.dat kt0/outt/FEL_00001000.dat; then
    pass "kT 0 in the file: -t gives the temperature" "refused without -t; with -t 1 the kT 1 result, alone and in batch mode"
  else fail "kT 0 in the file: -t gives the temperature" "exits $r0 $r1 $r2 $r3; see $C/kt0*.log"; fi
  # the network route above three axes (small network, fixed seed)
  "$PYTHON" "$LIB" pool 4d_network n4.czar > /dev/null
  if "$CZ" -i n4.czar -o n4.dat --nn-width 16 --nn-depth 2 --nn-steps 1500 --seed 7 > n4.log 2>&1; then
    check "4D network route, one-axis marginal" "$PYTHON" "$LIB" check 4d_network n4.dat
  else fail "4D network route" "exit $?; see $C/n4.log"; fi
  # the network route on request in 3D (--method nn), the whole surface through --marg 0,1,2
  if "$CZ" -i 3d_periodic.czar -o nn3d.dat --method nn --nn-width 32 --nn-depth 2 --nn-steps 1500 --seed 7 --marg 0,1,2 > nn3d.log 2>&1; then
    check "3D network route on request, whole surface" "$PYTHON" "$LIB" check 3d_periodic nn3d_z0_z1_z2.dat
  else fail "3D network route on request" "exit $?; see $C/nn3d.log"; fi
  # invalid command lines exit 1 and write nothing
  mkdir -p cli; i=0
  while IFS='|' read -r file args; do
    i=$((i + 1)); o="cli/bad$i.dat"
    # shellcheck disable=SC2086
    $TO "$CZ" -i "$file" -o "$o" $args > cli/bad$i.log 2>&1; rc=$?   # an accepted invalid line must not hang the suite
    if [ $rc = 1 ] && [ ! -e "$o" ]; then pass "invalid command line: $args" "exit 1, no output"
    else fail "invalid command line: $args" "exit $rc$([ -e "$o" ] && echo ', output written')"; fi
  done <<EOF
1d_flat.czar|-s -4
1d_flat.czar|-s oops
1d_flat.czar|-m 1
1d_flat.czar|-g 1
1d_flat.czar|-t oops
1d_flat.czar|--min-weight oops
1d_flat.czar|--nn-steps 1e5.5
1d_flat.czar|--seed -1
1d_flat.czar|-seed 7
1d_flat.czar|-ti-dims 0
1d_flat.czar|-grid 41
1d_flat.czar|--ti-dims foo
1d_flat.czar|--ti-dims 5
n4.czar|--marg 0,x
1d_flat.czar|--method mc
1d_flat.czar|--mc
1d_flat.czar|--method nn
1d_flat.czar|--nn-batch 2147483647
1d_flat.czar|--nn-width 50000 --nn-depth 2
EOF
  "$CZ" -i 1d_flat.czar -o plain.dat -g 121 > /dev/null 2>&1; "$CZ" -i 1d_flat.czar -o mcopts.dat -g 121 -n 1000 -h 0.2 > mcopts.log 2>&1; rc=$?
  if [ $rc = 0 ] && grep -q NOTE mcopts.log; then check "old Monte Carlo options accepted and ignored" "$PYTHON" "$LIB" same-values plain.dat mcopts.dat 0
  else fail "old Monte Carlo options accepted and ignored" "exit $rc"; fi
  # exit statuses and batch mode
  expect_exit "empty domain exits 3" 3 "$CZ" -i 1d_flat.czar -o empty.dat -g 121 --min-weight 1e30
  expect_exit "Poisson solve not converged exits 4" 4 "$CZ" -i 2d_periodic.czar -o cg.dat -g 63 --cg-iter 1
  expect_exit "missing batch directory exits 1" 1 "$CZ" -d "$C/no_such_dir" -o batch_missing -g 21
  mkdir -p dup; cp 1d_flat.czar dup/a.czar_kernels_100.dat; cp 1d_flat.czar dup/b.czar_kernels_100.dat
  "$CZ" -d dup -o dup_out -g 121 > dup.log 2>&1; rc=$?
  if [ $rc = 1 ] && [ -z "$(ls dup_out 2>/dev/null | grep FEL)" ]; then pass "batch: duplicate output names refused" "exit 1, nothing written"
  else fail "batch: duplicate output names refused" "exit $rc"; fi
  mkdir -p rep; cp 1d_flat.czar rep/fk.czar_kernels_00000100.0.dat; cp 1d_flat.czar rep/fk.czar_kernels_00000100.1.dat
  "$CZ" -d rep -o rep_out -g 121 > rep.log 2>&1; rc=$?
  if [ $rc = 0 ] && [ -f rep_out/FEL_00000100.0.dat ] && [ -f rep_out/FEL_00000100.1.dat ]; then pass "batch: multi-replica snapshots" "FEL_<step>.<replica>.dat"
  else fail "batch: multi-replica snapshots" "exit $rc; $(ls rep_out 2>/dev/null | tr '\n' ' ')"; fi
  # PLUMED's backups of an earlier run (bck.<N>.<name>) are not part of the series
  mkdir -p bck; for f in fk.czar_kernels_00000100.dat bck.0.fk.czar_kernels_00000100.dat bck.0.fk.czar_kernels_00000050.dat; do cp 1d_flat.czar bck/$f; done
  "$CZ" -d bck -o bck_out -g 121 > bck.log 2>&1; rc=$?
  if [ $rc = 0 ] && [ "$(ls bck_out 2>/dev/null | tr '\n' ' ')" = "FEL_00000100.dat " ]; then pass "batch: PLUMED backups are not read" "one output from three files"
  else fail "batch: PLUMED backups are not read" "exit $rc; $(ls bck_out 2>/dev/null | tr '\n' ' ')"; fi
  { echo "# snapshot_begin 10 1"; cat 1d_flat.czar; echo "# snapshot_end 10 1"; echo "# snapshot_begin 20 2"; head -4 1d_flat.czar; } > hist.czar.hist
  "$CZ" -i hist.czar.hist -o hist.dat -g 121 > hist.log 2>&1; rc=$?
  if [ $rc = 0 ] && grep -qi "trunc\|incomplete" hist.log; then check "history: truncated last frame, last complete frame used" "$PYTHON" "$LIB" same-values plain.dat hist.dat 0
  else fail "history: truncated last frame" "exit $rc"; fi
  # invalid kernel files are refused (exit 1, no output): two joined files, zero sigma0, a misspelt axis_estimator,
  # a periodic line short of dim
  grep -hv '^nkernels' 1d_flat.czar 2d_periodic.czar > joined.czar; sed 's/^sigma0 .*/sigma0 0/' 1d_flat.czar > sigma0.czar
  sed 's/^periodic 1 1$/periodic 1 1\naxis_estimator czar CZAR/' 2d_periodic.czar > estimator.czar
  sed 's/^periodic 1 1$/periodic 1/' 2d_periodic.czar > shortperiodic.czar
  for f in joined sigma0 estimator shortperiodic; do
    "$CZ" -i $f.czar -o $f.dat -g 61 > $f.log 2>&1; rc=$?
    if [ $rc = 1 ] && [ ! -e $f.dat ]; then pass "invalid kernel file refused: $f" "exit 1, no output"
    else fail "invalid kernel file refused: $f" "exit $rc"; fi
  done
  # a kernel at z = 1e12 on a periodic axis counts as the same kernel wrapped into the domain
  "$PYTHON" "$LIB" far-kernel 1d_periodic.czar far.czar wrapped.czar
  "$CZ" -i far.czar -o far.dat -g 121 > far.log 2>&1; "$CZ" -i wrapped.czar -o wrapped.dat -g 121 > wrapped.log 2>&1
  check "far periodic kernel equals its wrapped image" "$PYTHON" "$LIB" same-values far.dat wrapped.dat 1e-3
  # batch output names are not cut short: two snapshots into a directory whose path has 1014 characters
  mkdir -p longin; cp 1d_flat.czar longin/fk.czar_kernels_00000100.dat; cp 1d_restrained.czar longin/fk.czar_kernels_00000200.dat
  x=$(printf 'x%.0s' $(seq 200)); LD="$x/$x/$x/$x/$(printf 'y%.0s' $(seq 210))"; mkdir -p "$(dirname "$LD")"
  "$CZ" -d longin -o "$LD" -g 121 > long.log 2>&1; rc=$?
  if [ $rc = 0 ] && [ -f "$LD/FEL_00000100.dat" ] && [ -f "$LD/FEL_00000200.dat" ]; then pass "batch: long output directory" "both files written"
  else fail "batch: long output directory" "exit $rc; $(ls "$LD" 2>/dev/null | tr '\n' ' ')"; fi
  cd "$OUT"
fi

# ---------------------------------------------------------------------------------------------- PLUMED
section "PLUMED action ($FK_SRC)"
if ! command -v "$PLUMED" > /dev/null 2>&1; then
  skip "PLUMED section" "'$PLUMED' not found; set PLUMED"
else
  P="$OUT/plumed"; mkdir -p "$P"; cp "$FK_SRC" "$P/forcekernel.cpp"
  if (cd "$P" && "$PLUMED" mklib forcekernel.cpp > mklib.log 2>&1) && [ -f "$P/forcekernel.so" ]; then
    pass "PLUMED module build" "$("$PLUMED" info --version 2>/dev/null | head -1)"
    SO="$P/forcekernel.so"
    t1_inputs() { # dir nstep extra-plumed-lines sigma(yes/no)
      mkdir -p "$1"
      cat > "$1/pesmd.in" <<EOF
nstep       $2
tstep       0.005
temperature 1.0
friction    1.0
dimension   2
periodic    false
ipos        -1.0 0.0
idum        -4242
plumed      plumed.dat
EOF
      { echo "LOAD FILE=$SO"; echo "UNITS NATURAL"; echo "d1: DISTANCE ATOMS=1,2 COMPONENTS"
        echo "ff: CUSTOM ARG=d1.x,d1.y PERIODIC=NO FUNC=4*(x^2-1)^2+0.5*10*(1+0.8*tanh(2*x))*y^2"; echo "bb: BIASVALUE ARG=ff"
        echo "fk: FKERNELABF ARG=d1.x KAPPA=400 TEMP=1 $([ "$4" = yes ] && echo 'SIGMA=0.1') SIGMA_MIN=0.05 LAMBDA_MIN=-1.6 LAMBDA_MAX=1.6 BIASFACTOR=4 CZARSTRIDE=$2 STATESTRIDE=$2 SEED=777 $3"
      } > "$1/plumed.dat"
    }
    runp() { (cd "$1" && "$PLUMED" pesmd < pesmd.in > run.log 2>&1); }
    # T1: 1D double well with an entropic term, exact PMF known
    t1_inputs "$P/t1" 500000 "" yes
    if runp "$P/t1" && "$CZ" -i "$P/t1/fk.czar_kernels_00500000.dat" -o "$P/t1/fel.dat" > "$P/t1/czar.log" 2>&1; then
      check "T1 1D analytic PMF" "$PYTHON" "$LIB" t1-check "$P/t1/fel.dat" 0.3 0.45
    else fail "T1 1D analytic PMF" "see $P/t1"; fi
    # T2: 2D periodic surface with the zero-mean gauge
    if [ $QUICK = 1 ]; then skip "T2 2D periodic PMF" "--quick"
    else
      mkdir -p "$P/t2"
      cat > "$P/t2/pesmd.in" <<EOF
nstep       1000000
tstep       0.005
temperature 1.0
friction    1.0
dimension   2
periodic    true
min         -3.141592653589793 -3.141592653589793
max         3.141592653589793 3.141592653589793
ipos        2.0 0.0
idum        -97
plumed      plumed.dat
EOF
      { echo "LOAD FILE=$SO"; echo "UNITS NATURAL"; echo "d1: DISTANCE ATOMS=1,2 COMPONENTS"
        echo "phi: CUSTOM ARG=d1.x FUNC=x PERIODIC=-pi,pi"; echo "psi: CUSTOM ARG=d1.y FUNC=x PERIODIC=-pi,pi"
        echo "ff: CUSTOM ARG=phi,psi PERIODIC=NO FUNC=1.5*cos(x)+1.2*cos(y)+1.0*cos(x-y+0.5)+0.7*sin(2*x)+0.5*cos(2*y-1)"
        echo "bb: BIASVALUE ARG=ff"
        echo "fk: FKERNELABF ARG=phi,psi KAPPA=200,200 TEMP=1 SIGMA=0.15,0.15 SIGMA_MIN=0.1,0.1 BIASFACTOR=4 CZARSTRIDE=1000000 STATESTRIDE=1000000 SEED=4242"
      } > "$P/t2/plumed.dat"
      if runp "$P/t2" && "$CZ" -i "$P/t2/fk.czar_kernels_01000000.dat" -o "$P/t2/fel.dat" > "$P/t2/czar.log" 2>&1; then
        check "T2 2D periodic PMF (gauge on)" "$PYTHON" "$LIB" t2-check "$P/t2/fel.dat" 0.35
      else fail "T2 2D periodic PMF" "see $P/t2"; fi
    fi
    # T3: one periodic and one bounded axis (the gauge acts per slice of the bounded one)
    if [ $QUICK = 1 ]; then skip "T3 2D periodic + bounded PMF" "--quick"
    else
      mkdir -p "$P/t3"
      sed -e 's/^ipos .*/ipos        2.0 1.0/' -e 's/^idum .*/idum        -131/' "$P/t2/pesmd.in" > "$P/t3/pesmd.in"
      { echo "LOAD FILE=$SO"; echo "UNITS NATURAL"; echo "d1: DISTANCE ATOMS=1,2 COMPONENTS"
        echo "phi: CUSTOM ARG=d1.x FUNC=x PERIODIC=-pi,pi"; echo "yy: CUSTOM ARG=d1.y FUNC=x PERIODIC=NO"
        echo "ff: CUSTOM ARG=phi,yy PERIODIC=NO FUNC=1.5*cos(x)+0.7*sin(2*x)+2.0*(y^2-1)^2+0.8*cos(x)*y"
        echo "bb: BIASVALUE ARG=ff"
        echo "fk: FKERNELABF ARG=phi,yy KAPPA=200,200 TEMP=1 SIGMA=0.15,0.15 SIGMA_MIN=0.1,0.1 BIASFACTOR=4 LAMBDA_MIN=-3.141592653589793,-1.8 LAMBDA_MAX=3.141592653589793,1.8 CZARSTRIDE=1000000 STATESTRIDE=1000000 SEED=4243"
      } > "$P/t3/plumed.dat"
      if runp "$P/t3" && "$CZ" -i "$P/t3/fk.czar_kernels_01000000.dat" -o "$P/t3/fel.dat" > "$P/t3/czar.log" 2>&1; then
        check "T3 2D periodic + bounded PMF" "$PYTHON" "$LIB" t3-check "$P/t3/fel.dat" 0.35
      else fail "T3 2D periodic + bounded PMF" "see $P/t3"; fi
    fi
    # adaptive width (SIGMA omitted): the base width stays at the warmup estimate
    t1_inputs "$P/adaptive" 200000 "" no
    if runp "$P/adaptive"; then check "adaptive SIGMA keeps the warmup width" "$PYTHON" "$LIB" width-check "$P/adaptive/fk.state.dat"
    else fail "adaptive SIGMA" "see $P/adaptive/run.log"; fi
    # MAXFORCE saturation: one warning when the cap holds, none with the default
    t1_inputs "$P/maxforce" 50000 "MAXFORCE=2" yes
    if runp "$P/maxforce"; then
      n=$(grep -c "MAXFORCE=.*capped" "$P/maxforce/run.log"); n0=$(grep -c "MAXFORCE=.*capped" "$P/t1/run.log")
      if [ "$n" = 1 ] && [ "$n0" = 0 ]; then pass "MAXFORCE warning" "one line with MAXFORCE=2, none at the default"
      else fail "MAXFORCE warning" "$n lines with MAXFORCE=2, $n0 at the default"; fi
    else fail "MAXFORCE warning" "see $P/maxforce/run.log"; fi
    # ... and NOKERNELINFO (no diagnostics file) must not silence it
    t1_inputs "$P/maxforce_noinfo" 50000 "MAXFORCE=2 NOKERNELINFO" yes
    if runp "$P/maxforce_noinfo"; then
      n=$(grep -c "MAXFORCE=.*capped" "$P/maxforce_noinfo/run.log")
      if [ "$n" = 1 ]; then pass "MAXFORCE warning with NOKERNELINFO" "one line"
      else fail "MAXFORCE warning with NOKERNELINFO" "$n lines"; fi
    else fail "MAXFORCE warning with NOKERNELINFO" "see $P/maxforce_noinfo/run.log"; fi
    # periodic kernels must end before their antipode (pi/4 at NSIGMACUT 4): wide and automatic widths are capped, a
    # larger SIGMA_MIN is refused, an older wider state is clamped
    pw() { # dir FKERNELABF-keywords [surface] [restart] [extra-plumed-line]
      mkdir -p "$1"
      cat > "$1/pesmd.in" <<EOF
nstep       5000
tstep       0.005
temperature 1.0
friction    1.0
dimension   2
periodic    true
min         -3.141592653589793 -3.141592653589793
max         3.141592653589793 3.141592653589793
ipos        2.0 0.0
idum        -97
plumed      plumed.dat
EOF
      { echo "LOAD FILE=$SO"; echo "UNITS NATURAL"; echo "d1: DISTANCE ATOMS=1,2 COMPONENTS"
        echo "phi: CUSTOM ARG=d1.x FUNC=x PERIODIC=-pi,pi"; echo "psi: CUSTOM ARG=d1.y FUNC=x PERIODIC=-pi,pi"
        echo "ff: CUSTOM ARG=phi,psi PERIODIC=NO FUNC=${3:-1.5*cos(x)+1.2*cos(y)}"; echo "bb: BIASVALUE ARG=ff"
        echo "fk: FKERNELABF ARG=phi,psi TEMP=1 BIASFACTOR=4 KERNELSTRIDE=5000 CZARSTRIDE=5000 STATESTRIDE=5000 SEED=4242 $2"
        [ -n "${5:-}" ] && echo "$5"
      } > "$1/plumed.dat"
      [ -n "${4:-}" ] && sed -i '1i RESTART' "$1/plumed.dat"
      runp "$1"
    }
    if pw "$P/pwide" "KAPPA=200,200 SIGMA=1.0,1.0 SIGMA_MIN=0.1,0.1 NO_SILVERMAN" && grep -q "exceeds the periodic width limit" "$P/pwide/run.log"; then
      check "periodic kernels end before the antipode (SIGMA 1 rad)" "$PYTHON" "$LIB" periodic-width "$P/pwide/fk.kernels_00005000.dat" 6.283185307179586 4
    else fail "periodic kernels end before the antipode (SIGMA 1 rad)" "see $P/pwide/run.log"; fi
    if ! pw "$P/pwidemin" "KAPPA=200,200 SIGMA=0.3,0.3 SIGMA_MIN=0.9,0.1" && grep -q "SIGMA_MIN\[0\]=.*exceeds the periodic width limit" "$P/pwidemin/run.log"; then
      pass "SIGMA_MIN above the periodic width limit refused"
    else fail "SIGMA_MIN above the periodic width limit refused" "see $P/pwidemin/run.log"; fi
    if pw "$P/pauto" "KAPPA=200,200 SIGMA_MIN=0.1,0.1 NO_SILVERMAN" "0*x"; then
      check "periodic kernels end before the antipode (automatic width)" "$PYTHON" "$LIB" periodic-width "$P/pauto/fk.kernels_00005000.dat" 6.283185307179586 4
    else fail "periodic kernels end before the antipode (automatic width)" "see $P/pauto/run.log"; fi
    # fk.<cv>_springforce is the force of the row's bias across the period (fk.<cv>_fict is lambda after the step)
    if pw "$P/pspring" "KAPPA=200,200 SIGMA=0.3,0.3 SIGMA_MIN=0.1,0.1" "" "" \
          "PRINT ARG=phi,psi,fk.phi_fict,fk.psi_fict,fk.phi_springforce,fk.psi_springforce,fk.bias FILE=COLVAR FMT=%.17g"; then
      check "springforce is the force of the row's bias (periodic)" "$PYTHON" "$LIB" spring-rows "$P/pspring/COLVAR" 200 6.283185307179586
    else fail "springforce is the force of the row's bias (periodic)" "see $P/pspring/run.log"; fi
    # pesmd starts at step 0, so the copy is restamped to step 0 (a state ahead of the MD is refused)
    mkdir -p "$P/pold"; sed 's/^# Written at step 20000$/# Written at step 0/' "$HERE/fixtures/plumed_wide_20261023.state.dat" > "$P/pold/fk.state.dat"
    if pw "$P/pold" "KAPPA=200,200 SIGMA=0.9,0.9 SIGMA_MIN=0.1,0.1 NO_SILVERMAN" "" restart &&
       grep -q "restored widths above the periodic width limit were clamped" "$P/pold/run.log"; then
      check "a state of an earlier version with wider kernels is clamped on restart" "$PYTHON" "$LIB" czar-width "$P/pold/fk.czar_kernels_00005000.dat" 6.283185307179586 4
    else fail "a state of an earlier version with wider kernels is clamped on restart" "see $P/pold/run.log"; fi
    # driver: restart exactness, the restart guard, unit scaling
    D="$P/driver"; mkdir -p "$D"; (cd "$D" && "$PYTHON" "$LIB" traj traj.xyz)
    head -n $((301 * 4)) "$D/traj.xyz" > "$D/trajA.xyz"; tail -n +$((300 * 4 + 1)) "$D/traj.xyz" > "$D/trajB.xyz"
    drv() { # dir scale traj initial-step [first-line] [extra FKERNELABF flags] [last-line]
      local d=$1 s=$2 t=$3 st=$4 head=${5:-} fkx=${6:-} tail=${7:-}; mkdir -p "$d"
      { echo "LOAD FILE=$SO"; [ -n "$head" ] && echo "$head"; echo "UNITS LENGTH=nm ENERGY=kj/mol"; echo "d: DISTANCE ATOMS=1,2 NOPBC"
        echo "q: CUSTOM ARG=d FUNC=$s*x PERIODIC=NO"
        if [ "$s" = 1 ]; then echo "fk: FKERNELABF ARG=q KAPPA=5000 TEMP=300 SIGMA_MIN=0.0224 ADAPTIVE_SIGMA_STRIDE=50 PACE=1 REFRESH_STRIDE=20 LAMBDA_MIN=0.5 LAMBDA_MAX=1.5 CZARSTRIDE=100 STATESTRIDE=100 SEED=11 $fkx"
        else echo "fk: FKERNELABF ARG=q KAPPA=5e17 TEMP=300 SIGMA_MIN=2.24e-9 ADAPTIVE_SIGMA_STRIDE=50 PACE=1 REFRESH_STRIDE=20 LAMBDA_MIN=0.5e-7 LAMBDA_MAX=1.5e-7 MUXCLAMP=5e9 MAXFORCE=5e9 CZARSTRIDE=100 STATESTRIDE=100 SEED=11 $fkx"; fi
        [ -n "$tail" ] && echo "$tail"
      } > "$d/plumed.dat"
      (cd "$d" && "$PLUMED" driver --plumed plumed.dat --ixyz "$D/$t" --timestep 0.002 --initial-step "$st" > log 2>&1) 2> /dev/null
    }
    drv "$D/cont" 1 traj.xyz 0; drv "$D/split" 1 trajA.xyz 0; drv "$D/split" 1 trajB.xyz 300 RESTART
    if cmp -s "$D/cont/fk.state.dat" "$D/split/fk.state.dat"; then pass "restart: split run equals continuous run" "fk.state.dat identical"
    else fail "restart: split run equals continuous run" "fk.state.dat differs"; fi
    # fk.<cv>_springforce: the force of the row's bias, through the warmup and on the replayed step 300 of a split run
    pr="PRINT ARG=q,fk.q_fict,fk.q_springforce,fk.bias FILE=COLVAR FMT=%.17g"
    drv "$D/sfc" 1 traj.xyz 0 "" "" "$pr"; drv "$D/sfs" 1 trajA.xyz 0 "" "" "$pr"; drv "$D/sfs" 1 trajB.xyz 300 RESTART "" "$pr"
    check "springforce is the force of the row's bias" "$PYTHON" "$LIB" spring-rows "$D/sfc/COLVAR" 5000
    check "springforce on a replayed step" "$PYTHON" "$LIB" same-rows "$D/sfc/COLVAR" "$D/sfs/COLVAR"
    # a state written at step 300 cannot continue an MD that resumes at step 200
    drv "$D/half" 1 trajA.xyz 0; mkdir -p "$D/ahead"; cp "$D/half/fk.state.dat" "$D/ahead/"
    drv "$D/ahead" 1 trajB.xyz 200 RESTART; ra=$?
    if [ $ra != 0 ] && grep -q "after the step the MD resumes from" "$D/ahead/log"; then
      pass "restart guard: a state ahead of the MD is refused" "refused"
    else fail "restart guard: a state ahead of the MD is refused" "exit $ra; see $D/ahead/log"; fi
    # after a crash at step 321 the state file is of step 300 and the checkpoint state of step 200; two restarts that
    # end before their first step (plumed benchmark with no steps) leave both alone, and the run resumes from step 200
    if "$PLUMED" benchmark --help > /dev/null 2>&1; then
      head -n $((201 * 4)) "$D/traj.xyz" > "$D/trajC.xyz"; tail -n +$((200 * 4 + 1)) "$D/traj.xyz" > "$D/trajE.xyz"
      { sed -n "$((200 * 4 + 1)),$((321 * 4))p" "$D/traj.xyz"; sed -n '1,4p' "$D/traj.xyz" | sed '3s/^X [^ ]*/X nan/'; } > "$D/trajD.xyz"
      drv "$D/zero" 1 trajC.xyz 0; drv "$D/zero" 1 trajD.xyz 200 RESTART
      for i in 1 2; do (cd "$D/zero" && "$PLUMED" benchmark --plumed plumed.dat --natoms 2 --nsteps 0 > "log.zero$i" 2>&1); done
      drv "$D/zero" 1 trajE.xyz 200 RESTART; ra=$?
      if [ $ra = 0 ] && cmp -s "$D/cont/fk.state.dat" "$D/zero/fk.state.dat"; then
        pass "restarts that run no step leave the checkpoint state" "the crash restart from step 200 ends as the continuous run"
      else fail "restarts that run no step leave the checkpoint state" "exit $ra; see $D/zero/log"; fi
    else skip "restarts that run no step leave the checkpoint state" "needs plumed benchmark (PLUMED 2.10 or later)"; fi
    # a restart that only replays the last step leaves both checkpoint states (of steps 599 and 300) as they are
    drv "$D/replay" 1 trajA.xyz 0; drv "$D/replay" 1 trajB.xyz 300 RESTART; tail -n 4 "$D/traj.xyz" > "$D/trajL.xyz"
    drv "$D/replay" 1 trajL.xyz 599 RESTART; ra=$?
    if [ $ra = 0 ] && grep -q "^# Written at step 599$" "$D/replay/fk.state.cpt.dat" && grep -q "^# Written at step 300$" "$D/replay/fk.state.cpt_prev.dat"; then
      pass "a restart that only replays the last step keeps both checkpoint states" "steps 599 and 300"
    else fail "a restart that only replays the last step keeps both checkpoint states" "exit $ra; $(grep -h 'Written at step' "$D"/replay/fk.state.cpt*.dat | tr '\n' ' ')"; fi
    # engine checkpoints on consecutive steps each keep their state (the driver gives them from PLUMED 2.11 on)
    if "$PLUMED" driver --help 2>&1 | grep -q -- "--checkpoint-stride"; then
      mkdir -p "$D/cptall"; cp "$D/cont/plumed.dat" "$D/cptall/"
      (cd "$D/cptall" && "$PLUMED" driver --plumed plumed.dat --ixyz "$D/trajA.xyz" --timestep 0.002 --checkpoint-stride 1 > log 2>&1) 2> /dev/null; ra=$?
      if [ $ra = 0 ] && grep -q "^# Written at step 299$" "$D/cptall/fk.state.cpt.dat" && grep -q "^# Written at step 298$" "$D/cptall/fk.state.cpt_prev.dat"; then
        pass "checkpoints on consecutive steps keep their states" "steps 299 and 298 at the end of 301 steps"
      else fail "checkpoints on consecutive steps keep their states" "exit $ra; $(grep -h 'Written at step' "$D"/cptall/fk.state.cpt*.dat 2> /dev/null | tr '\n' ' ')"; fi
    else skip "checkpoints on consecutive steps keep their states" "needs plumed driver --checkpoint-stride (PLUMED 2.11 or later)"; fi
    # the width warmup (50 steps here) applies no force
    if awk '!/^#/ {n++; if (n <= 50 && ($4 != 0 || $5 != 0)) bad = 1} END {exit bad || n < 60}' "$D/sfc/COLVAR"; then
      pass "no spring force during the width warmup" "50 steps"
    else fail "no spring force during the width warmup" "see the first 50 rows of $D/sfc/COLVAR"; fi
    # the CZAR snapshot names the estimator of each axis, so czar_integrate does not decide from KAPPA
    if grep -q "^axis_estimator czar$" "$D/cont/fk.czar_kernels_00000599.dat"; then pass "CZAR snapshot names the estimator"
    else fail "CZAR snapshot names the estimator" "no axis_estimator line in $D/cont/fk.czar_kernels_00000599.dat"; fi
    # NUMERICAL_DERIVATIVES would run the step again on shifted arguments: the keyword is not accepted
    drv "$D/numder" 1 trajA.xyz 0 "" "NUMERICAL_DERIVATIVES"; ra=$?
    if [ $ra != 0 ] && grep -q "NUMERICAL_DERIVATIVES" "$D/numder/log"; then pass "NUMERICAL_DERIVATIVES refused"
    else fail "NUMERICAL_DERIVATIVES refused" "exit $ra; see $D/numder/log"; fi
    # a keyword given without a value (TAU=, as an unset shell variable leaves it) is refused: by the action with
    # PLUMED 2.11, which reads it as no value, and by PLUMED itself before
    nb=0; for k in KAPPA TAU FRICTION; do
      mkdir -p "$D/empty_$k"; sed "s#ARG=q KAPPA=5000#ARG=q KAPPA=5000 $k= #; s# KAPPA=5000 KAPPA= # KAPPA= #" "$D/cont/plumed.dat" > "$D/empty_$k/plumed.dat"
      (cd "$D/empty_$k" && "$PLUMED" driver --plumed plumed.dat --ixyz "$D/trajA.xyz" --timestep 0.002 > log 2>&1) 2> /dev/null; ra=$?
      { [ $ra != 0 ] && grep -q "$k needs one value or one per CV\|keyword $k could not be read correctly" "$D/empty_$k/log"; } || nb=$((nb + 1))
    done
    if [ $nb = 0 ]; then pass "KAPPA, TAU and FRICTION without a value refused"
    else fail "KAPPA, TAU and FRICTION without a value refused" "$nb of 3 not refused with the message; see $D/empty_*/log"; fi
    # the kernel-info file is written with PLUMED's fields and has a time field (PLUMED 2.11 trims it at a restart by it)
    if head -1 "$D/cont/fk.kernelinfo.dat" | grep -q "^#! FIELDS time step M zM neff " &&
       awk '!/^#/ {n++; if (NF != 9) bad = 1} END {exit bad || n < 5}' "$D/cont/fk.kernelinfo.dat"; then pass "kernel-info file has PLUMED's fields with a time field"
    else fail "kernel-info file has PLUMED's fields with a time field" "see $D/cont/fk.kernelinfo.dat"; fi
    # a vector argument is refused (PLUMED 2.9 has none)
    case "$("$PLUMED" info --version 2> /dev/null | head -1)" in
      2.9*) skip "a vector argument refused" "PLUMED 2.9 has no vector values" ;;
      *) mkdir -p "$D/vector"; sed -e 's#^d: DISTANCE.*#d: DISTANCE ATOMS1=1,2 ATOMS2=2,1 NOPBC#' -e '/^q: CUSTOM/d' -e 's#ARG=q#ARG=d#' "$D/cont/plumed.dat" > "$D/vector/plumed.dat"
         (cd "$D/vector" && "$PLUMED" driver --plumed plumed.dat --ixyz "$D/trajA.xyz" --timestep 0.002 > log 2>&1) 2> /dev/null; ra=$?
         if [ $ra != 0 ] && grep -q "is not a scalar" "$D/vector/log"; then pass "a vector argument refused"
         else fail "a vector argument refused" "exit $ra; see $D/vector/log"; fi ;;
    esac
    # a non-finite lambda domain or MAXFORCE is refused (PLUMED evaluates 1/0 to inf)
    mkdir -p "$D/lmaxinf"; sed 's#LAMBDA_MAX=1.5#LAMBDA_MAX=1/0#' "$D/cont/plumed.dat" > "$D/lmaxinf/plumed.dat"
    (cd "$D/lmaxinf" && "$PLUMED" driver --plumed plumed.dat --ixyz "$D/traj.xyz" --timestep 0.002 > log 2>&1) 2> /dev/null; ra=$?
    drv "$D/mfnan" 1 traj.xyz 0 "" "MAXFORCE=0/0"; rb=$?
    if [ $ra != 0 ] && grep -q "must be finite numbers" "$D/lmaxinf/log" && [ $rb != 0 ] && grep -q "MAXFORCE must be a finite number" "$D/mfnan/log"; then
      pass "non-finite LAMBDA_MAX and MAXFORCE refused"
    else fail "non-finite LAMBDA_MAX and MAXFORCE refused" "exits $ra and $rb; see $D/lmaxinf/log and $D/mfnan/log"; fi
    mkdir -p "$D/temperature"
    sed 's/TEMP=300/TEMP=-2/' "$D/cont/plumed.dat" > "$D/temperature/plumed.dat"
    if (cd "$D/temperature" && "$PLUMED" driver --plumed plumed.dat --ixyz "$D/trajA.xyz" --kt 2.5 > log 2>&1); then
      fail "undocumented negative TEMP refused"
    elif grep -q "TEMP must be > 0" "$D/temperature/log"; then pass "undocumented negative TEMP refused"
    else fail "undocumented negative TEMP refused" "see $D/temperature/log"; fi
    # z beyond a wall on the first step (zoutf) and through the width warmup (zoutw): lambda starts on the wall
    zout() { mkdir -p "$D/$1"; sed -e 's#LAMBDA_MAX=1.5#LAMBDA_MAX=0.9#' -e "$2" "$D/sfc/plumed.dat" > "$D/$1/plumed.dat"
             (cd "$D/$1" && "$PLUMED" driver --plumed plumed.dat --ixyz "$D/traj.xyz" --timestep 0.002 > log 2>&1) 2> /dev/null; }
    zout zoutf 's#ADAPTIVE_SIGMA_STRIDE=50#SIGMA=0.03#'; ra=$?; zout zoutw ''; rb=$?
    if [ $ra = 0 ] && [ $rb = 0 ] && awk '!/^#/ {d = $4 - 5000 * ($2 - 0.9); exit !(d * d < 1e-12)}' "$D/zoutf/COLVAR" &&
       awk '!/^#/ && $3 > 0.9 {bad = 1} END {exit bad}' "$D/zoutw/COLVAR"; then pass "z beyond a wall at the start: lambda starts on the wall"
    else fail "z beyond a wall at the start: lambda starts on the wall" "exits $ra and $rb; see $D/zoutf and $D/zoutw"; fi
    # without SIGMA_MIN there is no width floor, as in OPES (the CZAR file then gives the narrowest kernel as
    # sigma_min); with three or more CVs that is reported
    mkdir -p "$D/nomin" "$D/nomin3"; sed 's# SIGMA_MIN=0.0224##' "$D/cont/plumed.dat" > "$D/nomin/plumed.dat"
    (cd "$D/nomin" && "$PLUMED" driver --plumed plumed.dat --ixyz "$D/traj.xyz" --timestep 0.002 > log 2>&1) 2> /dev/null; ra=$?
    sed -e 's#^fk: FKERNELABF ARG=q KAPPA=5000 #q2: CUSTOM ARG=d FUNC=2*x PERIODIC=NO\nq3: CUSTOM ARG=d FUNC=3*x PERIODIC=NO\nfk: FKERNELABF ARG=q,q2,q3 KAPPA=5000 #' \
        -e 's#LAMBDA_MIN=0.5 LAMBDA_MAX=1.5#LAMBDA_MIN=0.5,1,1.5 LAMBDA_MAX=1.5,3,4.5#' "$D/nomin/plumed.dat" > "$D/nomin3/plumed.dat"
    (cd "$D/nomin3" && "$PLUMED" driver --plumed plumed.dat --ixyz "$D/trajA.xyz" --timestep 0.002 > log 2>&1) 2> /dev/null; rb=$?
    if [ $ra = 0 ] && ! grep -q "no SIGMA_MIN" "$D/nomin/log" && grep -q "^sigma_min_mode none" "$D/nomin/fk.czar_kernels_00000599.dat" &&
       [ $rb = 0 ] && grep -q "WARNING: no SIGMA_MIN with 3 CVs" "$D/nomin3/log"; then
      pass "no SIGMA_MIN: no width floor; reported with three CVs"
    else fail "no SIGMA_MIN: no width floor; reported with three CVs" "exits $ra and $rb; see $D/nomin and $D/nomin3"; fi
    # a CV that is not finite stops the run (q is infinite after t = 0.501)
    mkdir -p "$D/cvnan"; sed -e 's#^q: CUSTOM ARG=d FUNC=1\*x#t: TIME\nq: CUSTOM ARG=d,t VAR=x,y FUNC=x/step(0.501-y)#' "$D/cont/plumed.dat" > "$D/cvnan/plumed.dat"
    (cd "$D/cvnan" && "$PLUMED" driver --plumed plumed.dat --ixyz "$D/traj.xyz" --timestep 0.002 > log 2>&1) 2> /dev/null; ra=$?
    if [ $ra != 0 ] && grep -q "the argument q is not finite at step 251" "$D/cvnan/log"; then pass "a non-finite CV stops the run" "at step 251"
    else fail "a non-finite CV stops the run" "exit $ra; see $D/cvnan/log"; fi
    # a state of format 10 or older is refused
    mkdir -p "$D/fmt10"; sed 's/^format_version 14$/format_version 10/' "$D/half/fk.state.dat" > "$D/fmt10/fk.state.dat"
    drv "$D/fmt10" 1 trajB.xyz 300 RESTART; ra=$?
    if [ $ra != 0 ] && grep -q "format_version 10: formats 11 to 14 are read" "$D/fmt10/log"; then pass "a state of format 10 refused"
    else fail "a state of format 10 refused" "exit $ra; see $D/fmt10/log"; fi
    # UPDATE_IF skips the update, which reads the force of walls on lambda: refused on the skipped step, also when only
    # the last step is skipped (uiflast, which reaches the step-500 snapshot first); an always-true block changes nothing
    uif() { mkdir -p "$D/$1"; sed -e "s#^fk: #t: TIME\nUPDATE_IF ARG=$2\nfk: #" -e '$a UPDATE_IF ARG=q END' "$D/cont/plumed.dat" > "$D/$1/plumed.dat"
            (cd "$D/$1" && "$PLUMED" driver --plumed plumed.dat --ixyz "$D/traj.xyz" --timestep 0.002 > log 2>&1) 2> /dev/null; }
    nlast=$(( $(wc -l < "$D/traj.xyz") / 4 - 1 )); tlast=$(awk -v n=$nlast 'BEGIN { print (n - 0.5) * 0.002 }')
    uif uifnever "q MORE_THAN=100"; ra=$?; uif uiflast "t LESS_THAN=$tlast"; rb=$?; uif uifalways "q MORE_THAN=-100"; rc=$?
    if [ $ra != 0 ] && grep -q "cannot be inside an UPDATE_IF" "$D/uifnever/log" &&
       [ $rb != 0 ] && grep -q "cannot be inside an UPDATE_IF" "$D/uiflast/log" && [ -f "$D/uiflast/fk.czar_kernels_00000500.dat" ] &&
       [ $rc = 0 ] && cmp -s "$D/cont/fk.state.dat" "$D/uifalways/fk.state.dat"; then
      pass "FKERNELABF inside UPDATE_IF refused" "on the skipped step, also when it is only the last ($nlast); an always-true block leaves fk.state.dat identical"
    else fail "FKERNELABF inside UPDATE_IF refused" "exits $ra, $rb and $rc; see $D/uifnever, $D/uiflast and $D/uifalways"; fi
    # a failed state write reports its own errno, not the cleanup's, keeps the older state and makes no checkpoint state
    # from it; a failed checkpoint copy reports its errno too (directories block the temporary files)
    mkdir -p "$D/err1/fk.state.dat.tmp/x" "$D/err2/fk.state.cpt.dat.tmp/x"; cp "$D/half/fk.state.dat" "$D/err1/"; cp "$D/half/fk.state.dat" "$D/err2/"
    drv "$D/err1" 1 trajB.xyz 300 RESTART; ra=$?; drv "$D/err2" 1 trajB.xyz 300 RESTART; rb=$?
    if [ $ra = 0 ] && grep -q "state write to 'fk.state.dat' failed (errno=[0-9]*: Is a directory)" "$D/err1/log" &&
       cmp -s "$D/half/fk.state.dat" "$D/err1/fk.state.dat" && [ ! -e "$D/err1/fk.state.cpt.dat" ] &&
       [ $rb = 0 ] && grep -q "checkpoint state 'fk.state.cpt.dat' (errno=[0-9]*: Is a directory)" "$D/err2/log"; then
      pass "failed state writes report their own errno" "Is a directory; the older state kept, no checkpoint state made from it"
    else fail "failed state writes report their own errno" "exits $ra and $rb; see $D/err1/log and $D/err2/log"; fi
    # the loaded state is kept as bck.last.fk.state.dat; a run without a state, also with RESTART_ALLOW_FRESH, moves an
    # earlier run's files to bck.0.*; a non-numeric PLUMED_MAXBACKUP stops the run, as in PLUMED, and deletes nothing
    mkdir -p "$D/fresh" "$D/maxbck"
    for d in fresh maxbck; do cp "$D/half/fk.state.cpt.dat" "$D/half/fk.czar_kernels_00000200.dat" "$D/$d/"; done
    cp "$D/half/fk.state.dat" "$D/maxbck/"
    drv "$D/fresh" 1 traj.xyz 0 RESTART RESTART_ALLOW_FRESH; ra=$?
    (export PLUMED_MAXBACKUP=abc; drv "$D/maxbck" 1 traj.xyz 0); rb=$?
    if cmp -s "$D/half/fk.state.dat" "$D/split/bck.last.fk.state.dat" && [ -z "$(ls "$D/split" | grep 'fk.state.dat.bck')" ] &&
       [ $ra = 0 ] && cmp -s "$D/half/fk.state.cpt.dat" "$D/fresh/bck.0.fk.state.cpt.dat" &&
       cmp -s "$D/half/fk.czar_kernels_00000200.dat" "$D/fresh/bck.0.fk.czar_kernels_00000200.dat" &&
       cmp -s "$D/cont/fk.state.dat" "$D/fresh/fk.state.dat" &&
       [ $rb != 0 ] && grep -q "could not back up the FK files of an earlier run" "$D/maxbck/log" &&
       cmp -s "$D/half/fk.state.cpt.dat" "$D/maxbck/fk.state.cpt.dat"; then
      pass "backups of states and earlier runs" "bck.last of the loaded state; bck.0 with RESTART_ALLOW_FRESH; PLUMED_MAXBACKUP=abc refused"
    else fail "backups of states and earlier runs" "exits $ra and $rb; see $D/split, $D/fresh and $D/maxbck"; fi
    # a state written by a libstdc++ build (the half run's, as a fixture) continues the same lambda noise on this build
    mkdir -p "$D/xlib"; cp "$HERE/fixtures/plumed_libstdcxx_20261124.state.dat" "$D/xlib/fk.state.dat"
    drv "$D/xlib" 1 trajB.xyz 300 RESTART
    check "a state written with libstdc++ continues the same noise" "$PYTHON" "$LIB" same-noise "$D/cont/fk.state.dat" "$D/xlib/fk.state.dat" 1e-9
    # an RNG line in another library's form (libc++ writes the normal's parameters in hexadecimal) is refused
    mkdir -p "$D/rngfmt"
    awk '$1 == "RNG" {$0 = "RNG"; for (i = 0; i < 624; i++) $0 = $0 " 5489"; $0 = $0 " 0x0p+0 0x1p+0 0"} {print}' \
      "$D/half/fk.state.dat" > "$D/rngfmt/fk.state.dat"
    drv "$D/rngfmt" 1 trajB.xyz 300 RESTART; ra=$?
    if [ $ra != 0 ] && grep -q "parse 'RNG' failed (line malformed or truncated, or written by another C++ library)" "$D/rngfmt/log"; then
      pass "an RNG line in another C++ library's form refused"
    else fail "an RNG line in another C++ library's form refused" "exit $ra; see $D/rngfmt/log"; fi
    drv "$D/q" 1 traj.xyz 0; drv "$D/s" 1e-7 traj.xyz 0
    check "unit scaling: q and 1e-7 q give the same widths" "$PYTHON" "$LIB" scale-check "$D/q/fk.state.dat" "$D/s/fk.state.dat" 1e-7 1e-9
  else
    fail "PLUMED module build" "see $P/mklib.log"
  fi
fi

# ---------------------------------------------------------------------------------------------- Colvars
section "Colvars port"
V="$OUT/colvars"; mkdir -p "$V"; OV="$REPO/colvars-port/online-validation"
if (cd "$V" && PYTHONDONTWRITEBYTECODE=1 bash "$OV/run_online_validation.sh" "$REPO/colvars-port" > online.log 2>&1); then
  pass "Colvars source audit (online validation)" "$(grep -E 'passed' "$V/online.log" | tail -1)"
else fail "Colvars source audit" "see $V/online.log"; fi
# the trajectory comparator of run_exactness.sh passes only complete traces with the same steps and finite values
CT="$V/cmptraj"; mkdir -p "$CT"; CMP="$OV/mdharness/cmptraj.py"
printf '0 0 0 1.0 2.0\n1 1 0 1.5 2.5\n2 2 0 1.25 2.25\n' > "$CT/good.traj"; : > "$CT/empty.traj"
head -2 "$CT/good.traj" > "$CT/prefix.traj"; sed '2s/ 2.5$//' "$CT/good.traj" > "$CT/short.traj"
sed '3s/2.25$/nan/' "$CT/good.traj" > "$CT/nan.traj"; sed '2a 1 1 1 1.5 2.5' "$CT/good.traj" > "$CT/replay.traj"
while IFS='|' read -r f code what; do
  expect_exit "trajectory comparator: $what" "$code" "$PYTHON" "$CMP" "$CT/good.traj" "$CT/$f" "$f" --steps 0:2
done <<EOF
empty.traj|1|an empty trace fails
prefix.traj|1|a trace that stops early fails
short.traj|1|a short row fails
nan.traj|1|a non-finite value fails
replay.traj|0|a step evaluated twice counts once
good.traj|0|identical complete traces pass
EOF
if [ -z "${COLVARS_SRC:-}" ]; then
  skip "Colvars mini-MD harness" "set COLVARS_SRC to a Colvars checkout with colvars-port/fk-eabf-colvars.patch applied"
else
  if ! cmp -s "$COLVARS_SRC/src/colvarbias_fk.cpp" "$REPO/colvars-port/colvarbias_fk.cpp" || ! cmp -s "$COLVARS_SRC/src/colvarbias_fk.h" "$REPO/colvars-port/colvarbias_fk.h"; then
    fail "COLVARS_SRC carries this tree's FK files" "apply colvars-port/fk-eabf-colvars.patch to a clean checkout"
  else
    pass "COLVARS_SRC carries this tree's FK files"
    H="$OV/mdharness"
    if bash "$H/build.sh" "$COLVARS_SRC" "$V/fkmd" > "$V/build.log" 2>&1; then
      pass "mini-MD harness build" "$(grep -c -i warning "$V/build.log") warnings"
      check "Colvars transformed-coordinate unit labels" "$PYTHON" "$LIB" colvars-units "$V/fkmd" "$V/units"
      if [ $QUICK = 1 ]; then skip "harness exactness (run_exactness.sh)" "--quick"
      else expect_exit "harness exactness (run_exactness.sh)" 0 bash "$H/run_exactness.sh" "$V/fkmd" "$V/exactness"; fi
      mkdir -p "$V/adaptive" "$V/maxforce"
      grep -v -E '^\s*sigma0\b' "$H/cfg/dist.in" > "$V/adaptive/dist.in"
      if (cd "$V/adaptive" && "$V/fkmd" dist.in t.traj save 200000 state.txt txt > log 2>&1); then
        check "Colvars adaptive width keeps the warmup width" "$PYTHON" "$LIB" colvars-width "$V/adaptive/state.txt"
      else fail "Colvars adaptive width" "see $V/adaptive/log"; fi
      # a state written after one warmup sample loads (on a periodic axis its variance sum can round below zero)
      mkdir -p "$V/one"; grep -v -E '^\s*sigma0\b' "$H/cfg/mixed.in" > "$V/one/mixed.in"
      (cd "$V/one" && "$V/fkmd" mixed.in s.traj save 1 s.state txt > save.log 2>&1 && "$V/fkmd" mixed.in l.traj load s.state txt 10 > load.log 2>&1); ra=$?
      if [ $ra = 0 ]; then pass "a state with one warmup sample loads"; else fail "a state with one warmup sample loads" "exit $ra; see $V/one"; fi
      sed 's/^adaptive_M2 .*/adaptive_M2 -1e99 0/' "$V/one/s.state" > "$V/one/bad.state"
      cp "$V/one/s.state.eng" "$V/one/bad.state.eng"
      if (cd "$V/one" && "$V/fkmd" mixed.in b.traj load bad.state txt 10 > bad.out 2>&1); then
        fail "corrupt warmup second moment refused"
      elif grep -q "negative adaptive-sigma second moment" "$V/one/b.log"; then pass "corrupt warmup second moment refused"
      else fail "corrupt warmup second moment refused" "see $V/one/b.log"; fi
      mkdir -p "$V/nomin"; grep -v -E '^\s*sigmaMin\b' "$H/cfg/dist.in" > "$V/nomin/dist.in"; grep -v -E '^\s*sigmaMin\b' "$H/cfg/d4.in" > "$V/nomin/d4.in"
      (cd "$V/nomin" && "$V/fkmd" dist.in t.traj cont 2000 > log 2>&1); ra=$?
      (cd "$V/nomin" && "$V/fkmd" d4.in t4.traj cont 100 > log4 2>&1); rb=$?
      if [ $ra = 0 ] && ! grep -q "no sigmaMin" "$V/nomin/t.log" && grep -q "^sigma_min_mode none" "$V/nomin/t.fk1.czar" &&
         [ $rb = 0 ] && grep -q "WARNING: no sigmaMin with 4 colvars" "$V/nomin/t4.log"; then
        pass "Colvars without sigmaMin: no width floor; reported with four colvars"
      else fail "Colvars without sigmaMin: no width floor; reported with four colvars" "exits $ra and $rb; see $V/nomin"; fi
      sed 's/^  outputFreq 100$/  outputFreq 100\n  maxForce 0.5/' "$H/cfg/dist.in" > "$V/maxforce/dist.in"
      if (cd "$V/maxforce" && "$V/fkmd" dist.in t.traj cont 50000 > log 2>&1); then
        n=$(grep -c "maxForce capped" "$V/maxforce/t.log")   # the harness writes the Colvars log to <prefix>.log
        if [ "$n" = 1 ]; then pass "Colvars maxForce warning" "one line at maxForce 0.5"; else fail "Colvars maxForce warning" "$n lines"; fi
      else fail "Colvars maxForce warning" "see $V/maxforce/log"; fi
      # a non-finite colvar stops the run, on an ordinary axis (the distance of mixed.in) as on an extended one, where
      # Colvars' spring would leave lambda non-finite
      mkdir -p "$V/nan"
      (cd "$V/nan" && FKMD_NAN_STEP=1000 "$V/fkmd" "$H/cfg/mixed.in" t.traj cont 3000 > log 2>&1); rc=$?
      if [ $rc != 0 ] && grep -q 'colvar "r" or its extended coordinate is not finite at step 1000' "$V/nan/t.log"; then
        pass "Colvars non-finite ordinary colvar stops the run" "at step 1000"
      else fail "Colvars non-finite ordinary colvar stops the run" "exit $rc; see $V/nan/t.log"; fi
      mkdir -p "$V/nanext"
      (cd "$V/nanext" && FKMD_NAN_STEP=501 "$V/fkmd" "$H/cfg/phi.in" t.traj cont 1000 > log 2>&1); rc=$?
      if [ $rc != 0 ] && grep -q 'colvar "phi" or its extended coordinate is not finite at step 501' "$V/nanext/t.log" &&
         [ "$(tail -1 "$V/nanext/t.traj" | cut -d' ' -f1)" = 500 ]; then
        pass "Colvars non-finite extended colvar stops the run" "at step 501"
      else fail "Colvars non-finite extended colvar stops the run" "exit $rc; see $V/nanext/t.log"; fi
      # a window that contains the colvar's wrapping point is refused, and runs once wrapAround moves the point out
      mkdir -p "$V/window"
      sed 's/^  width 5.0$/  width 5.0\n  lowerBoundary 100\n  upperBoundary 260\n  reflectingLowerBoundary on\n  reflectingUpperBoundary on/' \
        "$H/cfg/phi.in" > "$V/window/seam.in"
      sed 's/^  dihedral {$/  dihedral {\n    wrapAround 180/' "$V/window/seam.in" > "$V/window/moved.in"
      (cd "$V/window" && "$V/fkmd" seam.in s.traj cont 100 > s.out 2>&1); ra=$?
      (cd "$V/window" && "$V/fkmd" moved.in m.traj cont 2000 > m.out 2>&1); rb=$?
      if [ $ra != 0 ] && grep -q "contains its wrapping point 180" "$V/window/s.log" && [ $rb = 0 ]; then
        pass "Colvars window containing the wrapping point refused" "runs with wrapAround 180"
      else fail "Colvars window containing the wrapping point refused" "exits $ra and $rb; see $V/window"; fi
      # stepZeroData needs sigma0: the warmup that measures it would count a continued run's first step twice
      mkdir -p "$V/szd"; sed 's/^  sigma0 10$/  stepZeroData on/' "$H/cfg/phi.in" > "$V/szd/phi.in"
      (cd "$V/szd" && "$V/fkmd" phi.in t.traj cont 100 > log 2>&1); rc=$?
      if [ $rc != 0 ] && grep -q "stepZeroData requires sigma0" "$V/szd/t.log"; then
        pass "Colvars stepZeroData without sigma0 refused"
      else fail "Colvars stepZeroData without sigma0 refused" "exit $rc; see $V/szd/t.log"; fi
      # a restart at another temperature (ord.in has no spring to reveal it) or the other zeroMeanPeriodic is refused
      mkdir -p "$V/rst"
      (cd "$V/rst" && FKMD_T=300 "$V/fkmd" "$H/cfg/ord.in" s.traj save 4010 ord.state txt > /dev/null 2>&1 &&
                      FKMD_T=300 "$V/fkmd" "$H/cfg/ord.in" sb.traj save 4010 ordb.state bin > /dev/null 2>&1 &&
                      FKMD_T=300 "$V/fkmd" "$H/cfg/phi.in" p.traj save 4010 phi.state bin > /dev/null 2>&1 &&
                      FKMD_T=300 "$V/fkmd" "$H/cfg/phi_zmoff.in" p0.traj save 4010 phi0.state txt > /dev/null 2>&1)
      (cd "$V/rst" && FKMD_T=300 "$V/fkmd" "$H/cfg/ord.in" t300.traj load ord.state txt 100 > t300.out 2>&1); ra=$?
      (cd "$V/rst" && FKMD_T=600 "$V/fkmd" "$H/cfg/ord.in" t600.traj load ord.state txt 100 > t600.out 2>&1); rb=$?
      (cd "$V/rst" && FKMD_T=600 "$V/fkmd" "$H/cfg/ord.in" b600.traj load ordb.state bin 100 > b600.out 2>&1); rc=$?
      if [ $ra = 0 ] && [ $rb != 0 ] && [ $rc != 0 ] && grep -q "does not match this run.*temperature" "$V/rst/t600.log"; then
        pass "Colvars restart at another temperature refused" "300 K continues, 600 K refused (text and binary)"
      else fail "Colvars restart at another temperature refused" "exits $ra (300 K), $rb and $rc (600 K); see $V/rst"; fi
      # ... and so is a change of the target temperature between two run statements
      (cd "$V/rst" && FKMD_T=300 FKMD_T_SPLIT=600 "$V/fkmd" "$H/cfg/ord.in" sp.traj split 2000 2000 > sp.out 2>&1); rc=$?
      if [ $rc != 0 ] && grep -q "target temperature changed during the run" "$V/rst/sp.log"; then
        pass "Colvars temperature change during the run refused"
      else fail "Colvars temperature change during the run refused" "exit $rc; see $V/rst/sp.log"; fi
      (cd "$V/rst" && "$V/fkmd" "$H/cfg/phi.in" z1.traj load phi.state bin 100 > z1.out 2>&1); ra=$?
      (cd "$V/rst" && "$V/fkmd" "$H/cfg/phi_zmoff.in" z0.traj load phi.state bin 100 > z0.out 2>&1); rb=$?
      (cd "$V/rst" && FKMD_T=300 "$V/fkmd" "$H/cfg/phi.in" z2.traj load phi0.state txt 100 > z2.out 2>&1); rc=$?
      if [ $ra = 0 ] && [ $rb != 0 ] && [ $rc != 0 ] && grep -q "written with zeroMeanPeriodic on and this run has it off" "$V/rst/z0.log" &&
         grep -q "written with zeroMeanPeriodic off and this run has it on" "$V/rst/z2.log"; then
        pass "Colvars restart with the other zeroMeanPeriodic refused" "same setting continues, the other refused both ways"
      else fail "Colvars restart with the other zeroMeanPeriodic refused" "exits $ra, $rb and $rc; see $V/rst"; fi
      # without a periodic axis zeroMeanPeriodic has no effect, so either setting continues
      (cd "$V/rst" && FKMD_T=300 "$V/fkmd" "$H/cfg/ord_zmoff.in" o0.traj load ord.state txt 100 > o0.out 2>&1); rc=$?
      if [ $rc = 0 ]; then pass "Colvars zeroMeanPeriodic ignored without a periodic axis" "restart with it off continues"
      else fail "Colvars zeroMeanPeriodic ignored without a periodic axis" "exit $rc; see $V/rst/o0.log"; fi
      # fkprobe: sigma0 60 deg is capped at 45 deg, so no kernel reaches its antipode
      mkdir -p "$V/probe"
      if (cd "$V/probe" && "$V/fkmd" "$H/cfg/phi_wide.in" w.traj save 20000 w.state txt > /dev/null 2>&1 &&
          "$V/fkprobe" "$H/cfg/phi_wide.in" w.state txt antipode > antipode.out 2>&1) && grep -q "RESULT: no jump" "$V/probe/antipode.out"; then
        pass "Colvars periodic kernels end before the antipode" "$(grep -h 'support radius' "$V/probe/antipode.out" | sed 's/ *->.*//; s/^ *//')"
      else fail "Colvars periodic kernels end before the antipode" "see $V/probe/antipode.out"; fi
      # a state of an earlier version with 60-degree kernels is refused for its older fingerprint, and, given this
      # run's fingerprint (that of w.state), for its widths above the 45-degree limit
      cp "$HERE"/fixtures/colvars_wide_20261023.state* "$V/probe/"
      fp=$(awk '$1 == "fk_state_fingerprint" {print $2}' "$V/probe/w.state")
      sed "s/^fk_state_fingerprint .*/fk_state_fingerprint $fp/" "$V/probe/colvars_wide_20261023.state" > "$V/probe/wide.state"
      cp "$V/probe/colvars_wide_20261023.state.eng" "$V/probe/wide.state.eng"
      (cd "$V/probe" && FKMD_T=300 "$V/fkmd" "$H/cfg/phi_wide.in" older.traj load colvars_wide_20261023.state txt 200 > older.out 2>&1); ra=$?
      (cd "$V/probe" && FKMD_T=300 "$V/fkmd" "$H/cfg/phi_wide.in" old.traj load wide.state txt 200 > old.out 2>&1); rc=$?
      if [ $ra != 0 ] && grep -q "configuration fingerprint of the state does not match" "$V/probe/older.log" &&
         [ -n "$fp" ] && [ $rc != 0 ] && grep -q "holds an invalid bandwidth" "$V/probe/old.log"; then
        pass "Colvars state of an earlier version with wider kernels refused" "for its older fingerprint, and with this run's for its widths"
      else fail "Colvars state of an earlier version with wider kernels refused" "exits $ra and $rc; see $V/probe/older.log and old.log"; fi
      # with three periodic cells, neighbor lists built at nearby points sum in the same order
      if (cd "$V/probe" && "$V/fkmd" "$H/cfg/phi_alias.in" a.traj save 20000 a.state txt > /dev/null 2>&1 &&
          "$V/fkprobe" "$H/cfg/phi_alias.in" a.state txt nlist-order > order.out 2>&1) && grep -q "RESULT: the summation order does not depend" "$V/probe/order.out"; then
        pass "Colvars neighbor-list order independent of the build point" "$(grep -h '^axis 0' "$V/probe/order.out")"
      else fail "Colvars neighbor-list order independent of the build point" "see $V/probe/order.out"; fi
      # calc_forces() with given coordinates gives the force there and leaves the records of the MD step alone
      if (cd "$V/probe" && "$V/fkprobe" "$H/cfg/phi_alias.in" a.state txt values > values.out 2>&1) && grep -q "RESULT: given values are used" "$V/probe/values.out"; then
        pass "Colvars calc_forces at given values" "$(grep -h '^force at the probe' "$V/probe/values.out" | sed 's/; the force differs.*//')"
      else fail "Colvars calc_forces at given values" "see $V/probe/values.out"; fi
    else fail "mini-MD harness build" "see $V/build.log"; fi
  fi
fi

# ---------------------------------------------------------------------------------------------- NAMD
section "NAMD library tests"
if [ -z "${NAMD_BIN:-}" ] || [ -z "${COLVARS_SRC:-}" ]; then
  skip "NAMD FK library tests" "set NAMD_BIN and COLVARS_SRC"
else
  N="$OUT/namd"; mkdir -p "$N"; L="$COLVARS_SRC/namd/tests/library"; cp -r "$L/Common" "$N/"
  for t in 000_distance-extended_fk 000_dihedral2-extended_fk 000_dihedral-extended-distance_fk; do
    cp -r "$L/$t" "$N/"; cd "$N/$t"
    run_failed=0
    for script in test*.namd; do
      base=${script%.namd}
      "$NAMD_BIN" +p4 "$script" > "$base.out" 2>&1 || run_failed=1
      grep "^colvars:" $base.out | grep -v 'Initializing the collective variables module' | grep -v 'Using NAMD interface, version' > $base.colvars.out
      [ -f $base.colvars.state ] && grep -sv '^  version ' $base.colvars.state | grep -sv '^  units ' > $base.colvars.state.stripped
    done
    nbad=0; nall=0; first=""
    for g in AutoDiff/*; do
      nall=$((nall + 1))
      "$PYTHON" "$OV/mdharness/spifflike.py" "$(basename "$g")" "$g" 1e-6 > /dev/null 2>&1 ||
        { nbad=$((nbad + 1)); [ -n "$first" ] || first=$(basename "$g"); }
    done
    if [ "$run_failed" != 0 ]; then fail "NAMD $t" "engine exited with an error; see $N/$t"
    elif [ $nbad = 0 ]; then pass "NAMD $t" "$nall files match the goldens at 1e-6"
    else fail "NAMD $t" "$nbad of $nall files differ (first: $first); CUDA builds are expected to differ at ~1e-4"; fi
    cd "$OUT"
  done
  # the two-dihedral case switches the exploration force on, in the first run and after its restart
  if grep -q '^z0 .* 1$' "$N/000_dihedral2-extended_fk/test.colvars.state" 2> /dev/null && grep -q '^z0 .* 1$' "$N/000_dihedral2-extended_fk/test.restart.colvars.state" 2> /dev/null &&
     awk '!/^#/ && $1 > 80 && ($6 != 0 || $11 != 0) {n++} END {exit !(n > 10)}' "$N/000_dihedral2-extended_fk/test.colvars.traj"; then
    pass "NAMD two-dihedral case reaches the exploration force" "switched on in both runs"
  else fail "NAMD two-dihedral case reaches the exploration force" "see the z0 line of the states in $N/000_dihedral2-extended_fk"; fi
  # stepZeroData with only geometric extended colvars: the first step is sampled (no total force is needed for it)
  mkdir -p "$N/stepzero"; cp "$L/000_distance-extended_fk/test.namd" "$N/stepzero/"
  sed 's/    CZARestimator on/    CZARestimator on\n    stepZeroData  on/' "$L/000_distance-extended_fk/test.in" > "$N/stepzero/test.in"
  (cd "$N/stepzero" && "$NAMD_BIN" +p4 test.namd > test.out 2>&1); ra=$?
  n0=$(grep -A1 '^fk_lambda_pool {' "$N/000_distance-extended_fk/test.colvars.state" 2> /dev/null | tail -1 | awk '{print $2 + 0}')
  n1=$(grep -A1 '^fk_lambda_pool {' "$N/stepzero/test.colvars.state" 2> /dev/null | tail -1 | awk '{print $2 + 0}')
  if [ $ra = 0 ] && [ -n "$n0" ] && [ "$n1" = "$((n0 + 1))" ]; then pass "stepZeroData with extended colvars only" "$n1 samples against $n0 without it"
  else fail "stepZeroData with extended colvars only" "exit $ra, $n1 samples against $n0; see $N/stepzero/test.out"; fi
  # scripted switches on the mixed case, where the distance's total force arrives one step late: with apply_force off
  # no FK force is taken off the stored samples, and with history_dependent off nothing is deposited
  for v in noapply nohist; do mkdir -p "$N/$v"; cp "$L/000_dihedral-extended-distance_fk/test.in" "$L/000_dihedral-extended-distance_fk/test.namd" "$N/$v/"; done
  echo 'cv bias fk1 set apply_force off' > "$N/noapply/test.prerun.tcl"; echo 'cv bias fk1 set history_dependent off' > "$N/nohist/test.prerun.tcl"
  for v in noapply nohist; do (cd "$N/$v" && "$NAMD_BIN" +p4 test.namd > test.out 2>&1); done
  check "apply_force off: the stored force is the total force" "$PYTHON" "$LIB" namd-noapply "$N/noapply/test.colvars.traj" "$N/noapply/test.colvars.state" 2
  if [ -f "$N/nohist/test.colvars.state" ] && [ "$(grep -A1 '^fk_lambda_pool {' "$N/nohist/test.colvars.state" | tail -1 | cut -d' ' -f1)" = 0 ]; then
    pass "history_dependent off: nothing is deposited" "empty pool after 20 steps"
  else fail "history_dependent off: nothing is deposited" "see $N/nohist"; fi

fi

echo; echo "== $NPASS passed, $NFAIL failed, $NSKIP skipped in $(( $(date +%s) - T0 )) s; outputs in $OUT"
[ $NFAIL = 0 ] || { echo "failed:$FAILED"; exit 1; }

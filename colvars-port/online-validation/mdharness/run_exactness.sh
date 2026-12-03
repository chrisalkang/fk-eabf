#!/usr/bin/env bash
# Run-boundary and restart exactness (continuous vs in-process split vs binary/text restart).
# Usage: run_exactness.sh <fkmd-binary> <outdir>   (exit 0 iff all checks pass)
# Each case runs in an emptied directory, every harness run must succeed, and every trajectory must hold
# each step 0..2000 with finite values.
if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <fkmd-binary> <outdir>" >&2
  exit 2
fi
H=$(cd "$(dirname "$0")" && pwd) || exit 1
B=$(command -v -- "$1") || { echo "Harness not found: $1" >&2; exit 1; }
case "$B" in /*) ;; *) B="$PWD/$B" ;; esac
O=$2
mkdir -p -- "$O" && cd -- "$O" || exit 1
O=$PWD; ok=0
fc() { grep -h "^diagnostics" "$1" | awk '{print $3}'; }
run() { # name harness-args...
  local m=$1; shift
  "$B" "$H/cfg/$c.in" "$m.traj" "$@" > "$m.out" 2>&1 || { echo "  RUN-FAILED $c $m: exit $?, see $O/$c/$m.out"; ok=1; }
}
for c in phi dist mixed; do
  rm -rf -- "$O/$c" || exit 1
  mkdir -p -- "$O/$c" && cd -- "$O/$c" || exit 1
  run cont cont 2000
  run splitA split 1000 1000
  run splitN split 1010 990
  run rbinA restart 1000 1000 bin
  run rbinN restart 1010 990 bin
  run rtxtA restart 1000 1000 txt
  for m in splitA splitN; do python3 "$H/cmptraj.py" cont.traj "$m.traj" "$c $m" --steps 0:2000 || ok=1; done
  for m in rbinA rbinN rtxtA; do python3 "$H/cmptraj.py" cont.traj "$m.traj" "$c $m" 1e-9 --steps 0:2000 || ok=1; done
  # The final states must agree on the number of freezes, and no pending sample may be dropped.
  f0=$(fc cont.colvars.state)
  for m in splitA splitN rbinA rbinN rtxtA; do
    [ -n "$f0" ] && [ "$(fc "$m.colvars.state")" = "$f0" ] || { echo "  FREEZES $c $m: $(fc "$m.colvars.state") vs cont $f0"; ok=1; }
  done
  echo "  freezes: $f0"
  if grep -l "dropping" *.log 2>/dev/null | sed 's/^/  DROP-LOG in /' | grep .; then ok=1; fi
  cd -- "$O" || exit 1
done
exit $ok

#!/usr/bin/env bash
# install_fk_into_namd.sh — drop the FK-eABF (colvarbias_fk) bias into an existing
# NAMD source tree's bundled Colvars, register it, and wire it into the build.
#
# Idempotent: safe to re-run (skips edits already applied).  An existing
# colvarbias_fk.{cpp,h} that differs from the one shipped here is kept as
# <file>.pre-fk-install-<date>-<time> before it is replaced.
#
# Usage:
#   ./install_fk_into_namd.sh /path/to/NAMD_Source [ARCH]
#     ARG1  NAMD source root (the dir containing ./colvars/src and the top Makefile)
#     ARG2  build arch dir name, e.g. Linux-x86_64-g++  (optional; only used to
#           run `make depends`+`make` for you. Omit to stop after the edits.)
#
# Environment:
#   FK_INSTALL_FORCE=1   continue when the bundled Colvars looks too old for FK, or
#                        colvarbias_fk.cpp fails the compile check (it will most likely
#                        not build).
#   CXX                  compiler for the compile check (default g++; skipped if absent).
#
# Run from this directory (it copies colvarbias_fk.{cpp,h} sitting next to it).
# Uses only POSIX awk/grep/cmp, so it runs with both GNU and BSD (macOS) tools.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NAMD="${1:?usage: $0 /path/to/NAMD_Source [ARCH]}"
ARCH="${2:-}"

# Colvars versions the FK sources were verified against: the oldest with the cvmodule API
# (upstream e552ada) and the base of fk-eabf-colvars.patch (upstream master 0ee1bff0).
MIN_COLVARS_VERSION="2026-05-22"
VERIFIED_COLVARS_VERSION="2026-12-03"
FK_FEATURE="Force-Kernel eABF (FK-eABF)"

SRC="$NAMD/colvars/src"
MOD="$SRC/colvarmodule.cpp"
MK="$SRC/Makefile.namd"
REFS="$SRC/colvarmodule_refs.h"
VERH="$SRC/colvars_version.h"
CGM="$NAMD/colvars/namd/cudaglobalmaster"
CGM_MK="$CGM/Makefile_common.namd"
CGM_DEP="$CGM/Make.depends"
STAMP="$(date +%Y%m%d-%H%M%S)"
TAB="$(printf '\t')"

warn() { echo "    WARNING: $*" >&2; }
die()  { echo "ERROR: $*" >&2; exit 1; }

# insert_after FILE ANCHOR TEXT [indent]: insert TEXT after the first line containing the
# literal ANCHOR, with "indent" indented like it; returns 1 if ANCHOR is absent.  FILE is
# rewritten in place (same inode and permissions), without sed -i.
insert_after() {
  local file="$1" anchor="$2" text="$3" indent="${4:-}" tmp
  grep -qF -- "$anchor" "$file" || return 1
  tmp="$(mktemp "${file}.fkinst.XXXXXX")"
  if FK_A="$anchor" FK_T="$text" FK_I="$indent" awk '
      BEGIN { a = ENVIRON["FK_A"]; n = split(ENVIRON["FK_T"], t, "\n"); ind_on = (ENVIRON["FK_I"] != "") }
      { print }
      !done && index($0, a) {
        ind = ""
        if (ind_on) { match($0, /^[ \t]*/); ind = substr($0, 1, RLENGTH) }
        for (i = 1; i <= n; i++) print ((t[i] == "") ? "" : ind t[i])
        done = 1
      }' "$file" > "$tmp"; then
    cat "$tmp" > "$file"; rm -f "$tmp"
  else
    rm -f "$tmp"; return 1
  fi
}

# backup_file FILE: copy FILE to FILE.pre-fk-install-STAMP[.N]; prints the new name.
backup_file() {
  local f="$1" b="$1.pre-fk-install-$STAMP" n=1
  while [ -e "$b" ]; do b="$1.pre-fk-install-$STAMP.$n"; n=$((n + 1)); done
  cp -p "$f" "$b"
  echo "$b"
}

for f in "$SRC" "$MOD" "$MK"; do
  [ -e "$f" ] || die "$f not found — is '$NAMD' a NAMD source root with bundled Colvars?"
done
for f in colvarbias_fk.cpp colvarbias_fk.h; do
  [ -f "$HERE/$f" ] || die "$HERE/$f missing (run this from the colvars-port dir)."
done

echo "==> 0/6  check the bundled Colvars"
force="${FK_INSTALL_FORCE:-0}"
incompatible() {
  if [ "$force" = 1 ]; then warn "$* (continuing: FK_INSTALL_FORCE=1)"
  else die "$*  Update Colvars first (update-colvars-code.sh), or set FK_INSTALL_FORCE=1 to try anyway."; fi
}
ver=""
[ -f "$VERH" ] && ver="$(awk -F'"' '/^#define COLVARS_VERSION /{print $2; exit}' "$VERH")"
if [ -z "$ver" ]; then
  warn "cannot read COLVARS_VERSION from $VERH; FK was verified against Colvars $MIN_COLVARS_VERSION to $VERIFIED_COLVARS_VERSION."
elif [[ "$ver" < "$MIN_COLVARS_VERSION" ]]; then
  incompatible "bundled Colvars is $ver; FK needs $MIN_COLVARS_VERSION or later (the cvmodule API)."
elif [[ "$ver" > "$VERIFIED_COLVARS_VERSION" ]]; then
  warn "bundled Colvars is $ver, newer than the verified $VERIFIED_COLVARS_VERSION (upstream master 0ee1bff0); the compile check below decides."
else
  echo "    Colvars $ver (verified range $MIN_COLVARS_VERSION to $VERIFIED_COLVARS_VERSION)"
fi
grep -q 'colvarmodule \*cvmodule_in' "$SRC/colvarbias.h" 2>/dev/null || \
  incompatible "colvarbias.h has no colvarbias(colvarmodule *cvmodule_in, ...) constructor, which FK uses."
grep -q 'int cite_feature' "$SRC/colvarmodule.h" 2>/dev/null || \
  incompatible "colvarmodule.h has no cite_feature(), which FK uses."
grep -q 'parse_biases_type<' "$MOD" || die "no parse_biases_type<...> calls in $MOD; cannot register the bias."

# Colvars before the object-typed colvardeps constructor (2026-05-22 and earlier) builds the
# bias from the module alone: install a copy with that constructor call.
STAGE="$(mktemp -d "${TMPDIR:-/tmp}/fk-install.XXXXXX")"
trap 'rm -rf "$STAGE"' EXIT
cp "$HERE/colvarbias_fk.cpp" "$HERE/colvarbias_fk.h" "$STAGE/"
if ! grep -q 'object_t' "$SRC/colvardeps.h"; then
  FK_OLD='colvardeps(colvardeps::object_t::colvarbias, cvmodule_in)' FK_NEW='colvardeps(cvmodule_in)' awk '
    BEGIN { o = ENVIRON["FK_OLD"]; n = ENVIRON["FK_NEW"] }
    { i = index($0, o); if (i) $0 = substr($0, 1, i - 1) n substr($0, i + length(o)); print }
  ' "$HERE/colvarbias_fk.cpp" > "$STAGE/colvarbias_fk.cpp"
  grep -qF 'colvardeps(cvmodule_in)' "$STAGE/colvarbias_fk.cpp" || die "could not adapt the colvardeps constructor call."
  echo "    colvardeps.h has no object type: colvarbias_fk.cpp constructs colvardeps from the module alone"
fi

echo "==> 1/6  compile FK against this Colvars"
# Before anything registers it, so an incompatible tree stops here and NAMD still builds
# without FK.
if command -v "${CXX:-g++}" > /dev/null 2>&1; then
  if probe="$("${CXX:-g++}" -std=c++17 -fsyntax-only -I"$SRC" "$STAGE/colvarbias_fk.cpp" 2>&1)"; then
    echo "    colvarbias_fk.cpp compiles against this Colvars"
  else
    printf '%s\n' "$probe" | grep -m 3 'error' >&2 || true
    incompatible "colvarbias_fk.cpp does not compile against the Colvars in $SRC (first errors above)."
  fi
else
  warn "no C++ compiler (${CXX:-g++}) found; skipping the compile check."
fi

echo "==> 2/6  copy source files into $SRC"
header_replaced=0
for f in colvarbias_fk.cpp colvarbias_fk.h; do
  if [ -f "$SRC/$f" ]; then
    if cmp -s "$STAGE/$f" "$SRC/$f"; then
      echo "    $f already current — skip"
      continue
    fi
    b="$(backup_file "$SRC/$f")"
    echo "    existing $f differs; kept as $(basename "$b")"
    [ "$f" = colvarbias_fk.h ] && header_replaced=1
  fi
  cp "$STAGE/$f" "$SRC/$f"
  echo "    installed $f"
done

echo "==> 3/6  register the include + bias factory in colvarmodule.cpp"
if grep -qF '#include "colvarbias_fk.h"' "$MOD"; then
  echo "    include already present — skip"
else
  insert_after "$MOD" '#include "colvarbias_opes.h"' '#include "colvarbias_fk.h"' || \
  insert_after "$MOD" '#include "colvarbias_meta.h"' '#include "colvarbias_fk.h"' || \
    die "failed to add the FK include to $MOD (no colvarbias_opes.h/colvarbias_meta.h include found)"
  echo "    added #include \"colvarbias_fk.h\""
fi
if grep -qF 'parse_biases_type<colvarbias_fk>' "$MOD"; then
  echo "    factory already registered — skip"
else
  factory="$(printf '\n%s\n%s' '/// initialize FK-eABF instances' 'parse_biases_type<colvarbias_fk>(conf, "fk");')"
  insert_after "$MOD" 'parse_biases_type<colvarbias_opes>' "$factory" indent || \
  insert_after "$MOD" 'parse_biases_type<colvarbias_meta>' "$factory" indent || \
    die "failed to register the FK factory in $MOD"
  echo "    registered  parse_biases_type<colvarbias_fk>(conf, \"fk\");"
fi

echo "==> 4/6  citation entries (colvarmodule_refs.h), so cite_feature() knows FK-eABF"
if [ ! -f "$REFS" ]; then
  warn "$REFS not found; FK will log 'cannot cite unknown feature' and is missing from the citation report."
else
  # The file is a list of statements #included inside colvarmodule::usage::usage(),
  # so entries can go at its end.
  [ -n "$(tail -c 1 "$REFS")" ] && echo >> "$REFS"
  if grep -qF 'paper_count_[std::string("Kang2026")]' "$REFS"; then
    echo "    paper entry Kang2026 already present — skip"
  else
    cat >> "$REFS" <<'EOF'

  paper_count_[std::string("Kang2026")] = 0;
  paper_url_[std::string("Kang2026")] = "https://doi.org/10.1021/acs.jctc.6c00879";
  paper_bibtex_[std::string("Kang2026")] =
    "\n"
    "@article{Kang2026,\n"
    "  author = {Kang, Christopher and Verma, Rahul and Sonpal, Aditya and Shoji, Alyson and Chipot, Christophe and Pfaendtner, Jim},\n"
    "  title = {A Force-Kernel Reformulation of the Extended-System Adaptive Biasing Force for Free-Energy Calculations},\n"
    "  journal = {J. Chem. Theory Comput.},\n"
    "  year = {2026},\n"
    "  volume = {22},\n"
    "  number = {14},\n"
    "  pages = {7313-7325},\n"
    "  doi = {10.1021/acs.jctc.6c00879},\n"
    "  url = {https://doi.org/10.1021/acs.jctc.6c00879}\n"
    "}\n";
EOF
    echo "    added paper entry Kang2026"
  fi
  if grep -qF "feature_paper_map_[std::string(\"$FK_FEATURE\")]" "$REFS"; then
    echo "    feature entry already present — skip"
  else
    printf '\n  feature_count_[std::string("%s")] = 0;\n  feature_paper_map_[std::string("%s")] = "Kang2026";\n' \
      "$FK_FEATURE" "$FK_FEATURE" >> "$REFS"
    echo "    added feature entry \"$FK_FEATURE\""
  fi
fi

echo "==> 5/6  add colvarbias_fk to the build lists"
if grep -qF 'colvarbias_fk.o' "$MK"; then
  echo "    Makefile.namd: object already listed — skip"
else
  insert_after "$MK" '$(DSTDIR)/colvarbias_abf.o \' "${TAB}\$(DSTDIR)/colvarbias_fk.o \\" || \
    die "failed to add the object line to $MK (no \$(DSTDIR)/colvarbias_abf.o entry)"
  echo "    Makefile.namd: added \$(DSTDIR)/colvarbias_fk.o"
fi
if grep -qF '$(COLVARSSRCDIR)/colvarbias_' "$MK" && ! grep -qF 'colvarbias_fk.cpp' "$MK"; then
  # keep the source list (as update-colvars-code.sh would generate it) consistent
  insert_after "$MK" '$(COLVARSSRCDIR)/colvarbias_alb.cpp \' "${TAB}\$(COLVARSSRCDIR)/colvarbias_fk.cpp \\" || \
  insert_after "$MK" '$(COLVARSSRCDIR)/colvarbias_abf.cpp \' "${TAB}\$(COLVARSSRCDIR)/colvarbias_fk.cpp \\" || \
    warn "could not add colvarbias_fk.cpp to the COLVARSSRCS list of $MK (not used by NAMD's own build)"
  grep -qF 'colvarbias_fk.cpp' "$MK" && echo "    Makefile.namd: added \$(COLVARSSRCDIR)/colvarbias_fk.cpp"
fi

# CudaGlobalMaster plugin (GPU-resident builds): its object list and its static
# Make.depends, which has one explicit rule per object.
fk_plugin_rule() {
  # Print the plugin rule for colvarbias_fk.o: the one in the full upstream patch when
  # every file it names exists in this tree, otherwise the colvarbias_opes.o rule of
  # this tree with opes -> fk (same Colvars headers, all present here).
  local p="$HERE/fk-eabf-colvars.patch" rule="" dep ok=1
  if [ -f "$p" ]; then
    rule="$(awk '/^\+obj\/libcudaglobalmastercolvars\/colvarbias_fk\.o:/ {f = 1}
                 f { print substr($0, 2) }
                 f && /^\+\t\$\(CXX\)/ { exit }' "$p")"
    if [ -n "$rule" ]; then
      while IFS= read -r dep; do
        case "$dep" in "$TAB"obj/*|"$TAB\$("*|obj/*) continue ;; esac
        dep="${dep#"$TAB"}"; dep="${dep% \\}"
        [ -e "$NAMD/$dep" ] || { ok=0; break; }
      done <<< "$(printf '%s\n' "$rule" | sed -n '2,$p')"
      [ "$ok" = 1 ] && { printf '%s\n' "$rule"; return 0; }
    fi
  fi
  awk '/^obj\/libcudaglobalmastercolvars\/colvarbias_opes\.o:/ {f = 1}
       f { gsub(/colvarbias_opes/, "colvarbias_fk"); print }
       f && /^\t\$\(CXX\)/ { exit }' "$CGM_DEP"
}
if [ ! -f "$CGM_MK" ]; then
  echo "    no colvars/namd/cudaglobalmaster/Makefile_common.namd — skip the CudaGlobalMaster plugin"
elif grep -qF 'colvarbias_fk.o' "$CGM_MK" && { [ ! -f "$CGM_DEP" ] || grep -qF 'colvarbias_fk.o:' "$CGM_DEP"; }; then
  echo "    CudaGlobalMaster plugin: already listed — skip"
elif [ ! -f "$CGM_DEP" ]; then
  warn "$CGM_DEP not found; colvarbias_fk.o not added to the CudaGlobalMaster plugin (its build needs a rule for it)."
else
  if ! grep -qF 'colvarbias_fk.o:' "$CGM_DEP"; then
    rule="$(fk_plugin_rule)"
    if [ -z "$rule" ]; then
      warn "no colvarbias_opes.o rule in $CGM_DEP to derive one for FK; CudaGlobalMaster plugin left unchanged."
    else
      insert_after "$CGM_DEP" '$(COPTO)obj/libcudaglobalmastercolvars/colvarbias_opes.o ' "$rule" || \
        printf '%s\n' "$rule" >> "$CGM_DEP"
      echo "    plugin Make.depends: added the colvarbias_fk.o rule"
    fi
  fi
  if grep -qF 'colvarbias_fk.o:' "$CGM_DEP"; then
    # colvarmodule.o includes colvarbias_fk.h: list it, so a header change rebuilds it
    if ! awk '/^[^\t].*:/ { r = $1 } r == "obj/libcudaglobalmastercolvars/colvarmodule.o:" && /colvarbias_fk\.h/ { f = 1 } END { exit !f }' "$CGM_DEP"; then
      tmp="$(mktemp "${CGM_DEP}.fkinst.XXXXXX")"
      awk '/^[^\t].*:/ { r = $1 } { print }
           r == "obj/libcudaglobalmastercolvars/colvarmodule.o:" && $0 == "\tcolvars/src/colvarbias_opes.h \\" { print "\tcolvars/src/colvarbias_fk.h \\" }' \
        "$CGM_DEP" > "$tmp" && cat "$tmp" > "$CGM_DEP"
      rm -f "$tmp"
    fi
    if ! grep -qF 'colvarbias_fk.o' "$CGM_MK"; then
      insert_after "$CGM_MK" '$(COLVARSCUDAGMPLUGINDSTDIR)/colvarbias_opes.o \' "${TAB}\$(COLVARSCUDAGMPLUGINDSTDIR)/colvarbias_fk.o \\" || \
      insert_after "$CGM_MK" '$(COLVARSCUDAGMPLUGINDSTDIR)/colvarbias_abf.o \' "${TAB}\$(COLVARSCUDAGMPLUGINDSTDIR)/colvarbias_fk.o \\" || \
        warn "could not add colvarbias_fk.o to $CGM_MK"
      grep -qF 'colvarbias_fk.o' "$CGM_MK" && echo "    plugin Makefile_common.namd: added colvarbias_fk.o"
    fi
  fi
fi

if [ "$header_replaced" = 1 ]; then
  echo "    NOTE: colvarbias_fk.h changed.  In existing build dirs remove obj/colvar*.o (and"
  echo "          the plugin's obj/libcudaglobalmastercolvars/*.o) before rebuilding: an object"
  echo "          compiled against the old class layout is silent memory corruption."
fi

echo "==> 6/6  regenerate dependencies + build"
if [ -n "$ARCH" ]; then
  [ -d "$NAMD/$ARCH" ] || die "build dir $NAMD/$ARCH not found (did you run ./config $ARCH?)."
  NPROC="$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)"
  ( cd "$NAMD/$ARCH" && make depends && make -j"$NPROC" )
  BIN="$NAMD/$ARCH/namd3"
  echo
  if [ -x "$BIN" ] && nm "$BIN" 2>/dev/null | grep -q colvarbias_fk; then
    echo "SUCCESS: FK bias compiled into $BIN"
  else
    echo "Built, but verify manually:  nm $BIN | grep colvarbias_fk"
  fi
else
  cat <<EOF
    (skipped build — no ARCH given)
    Finish manually from your build dir:
        cd $NAMD/<ARCH>
        make depends        # MANDATORY — else 'No rule to make target colvarbias_fk.o'
        make -j<N>
    Verify:  nm namd3 | grep colvarbias_fk   # nonzero => FK is in
EOF
fi

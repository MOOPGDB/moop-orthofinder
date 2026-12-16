#!/bin/bash
# Checks lib/conf.sh behaves the same as in every MOOP tool repo: -c, --conf, --conf=, ./<name>, error when none.
set -u
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
mkdir -p "$T/work" "$T/other"; echo 'X=1' > "$T/work/tool.conf"
fails=0
check() {  # check <description> <expected conf or ERROR> <dir> [args...]
  local what=$1 want=$2 dir=$3; shift 3
  got=$(cd "$dir" && bash -c 'source "$0/lib/conf.sh"; find_conf tool.conf "$@"; echo "$CONF|${ARGS[*]}"' "$REPO" "$@" 2>/dev/null) || got=ERROR
  if [ "$got" = "$want" ]; then echo "ok   $what"; else echo "FAIL $what: got '$got', want '$want'"; fails=$((fails+1)); fi
}
check "-c FILE"           "$T/work/tool.conf|a b" "$T/other" a -c "$T/work/tool.conf" b
check "--conf FILE"       "$T/work/tool.conf|a"   "$T/other" --conf "$T/work/tool.conf" a
check "--conf=FILE"       "$T/work/tool.conf|"    "$T/other" "--conf=$T/work/tool.conf"
check "./tool.conf"       "$T/work/tool.conf|x"   "$T/work"  x
check "relative -c"       "$T/work/tool.conf|"    "$T"       -c work/tool.conf
check "none -> error"     "ERROR"                 "$T/other" x
check "missing -c file"   "ERROR"                 "$T/work"  -c nope.conf
check "-c without file"   "ERROR"                 "$T/work"  -c
[ $fails -eq 0 ] && echo "all ok" || { echo "$fails failed"; exit 1; }

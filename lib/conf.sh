# conf.sh v1 -- the same file in every MOOP tool repo (lib/conf.sh); change it in all of them together.
# Settings file lookup, the same in every script of this repo (and every MOOP tool):
#   -c FILE | --conf FILE | --conf=FILE   anywhere in the arguments
#   otherwise ./<name> in the folder you run from
# Stops when there is none. Sets CONF (absolute path) and ARGS (the arguments without -c/--conf),
# and prints "config: <path>" on stderr.
#   source "$HERE/lib/conf.sh"; find_conf oma.conf "$@"; set -- "${ARGS[@]}"
find_conf() {
  local name=$1 repo; shift
  repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
  CONF=; ARGS=()
  while [ $# -gt 0 ]; do
    case $1 in
      -c|--conf) [ $# -ge 2 ] || { echo "ERROR: $1 needs a file name" >&2; exit 1; }
                 CONF=$2; shift 2 ;;
      --conf=*)  CONF=${1#--conf=}; shift ;;
      *)         ARGS+=("$1"); shift ;;
    esac
  done
  if [ -z "$CONF" ]; then
    CONF=./$name
    [ -r "$CONF" ] || { echo "ERROR: no settings file: give -c FILE, or run from the folder that has $name (template: $repo/$name.example)" >&2; exit 1; }
  fi
  [ -r "$CONF" ] || { echo "ERROR: cannot read settings file $CONF" >&2; exit 1; }
  CONF=$(cd "$(dirname "$CONF")" && pwd)/$(basename "$CONF")
  echo "config: $CONF" >&2
}

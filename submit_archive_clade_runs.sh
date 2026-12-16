#!/usr/bin/bash
# Submits archive_clade_runs.sh as one Slurm job (clades one after another).
#   bash submit_archive_clade_runs.sh [-c orthofinder.conf] --all     or   <clade> [<clade> ...]
# Log: $OF_ROOT/archive_logs/. Job name: OF_ARCHIVE_JOB_NAME (default of_archive_<user>).
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# settings: -c/--conf FILE, else ./orthofinder.conf (lib/conf.sh)
source "$HERE/lib/conf.sh"; find_conf orthofinder.conf "$@"; set -- "${ARGS[@]}"
# shellcheck disable=SC1090
source "$CONF"
[ -n "${OF_ARCHIVE:-}" ] || { echo "ERROR: OF_ARCHIVE not set in $CONF" >&2; exit 1; }
[ $# -gt 0 ] || { sed -n '2,4p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
LOGS=$OF_ROOT/archive_logs; mkdir -p "$LOGS"
args=$(printf "'%s' " "$@")
# pass the absolute settings path, so the job does not depend on where it starts
sbatch --job-name="${OF_ARCHIVE_JOB_NAME:-of_archive_$USER}" \
  --cpus-per-task=1 --mem=4G --time=8:00:00 --output="$LOGS/archive_%j.log" \
  --wrap="bash '$HERE/archive_clade_runs.sh' --conf '$CONF' $args"

#!/usr/bin/bash
# Copies finished OrthoFinder clade runs from their run folders (OF_ROOT) to their final location
# (OF_ARCHIVE in orthofinder.conf), and writes a README.md per clade. Nothing in the run folder is changed.
#
#   bash archive_clade_runs.sh [-c orthofinder.conf] <clade> [<clade> ...]
#   bash archive_clade_runs.sh [-c orthofinder.conf] --all      every run folder with clade.tsv under OF_ROOT
#
# A clade counts as finished when MOOP_DATA/.clades/<clade>/homologs.sqlite exists; its meta.results names the
# OrthoFinder results folder it was built from, and only that results folder is copied.
# Per clade, in OF_ARCHIVE/<clade>/:
#   results/Results_<date>_<job>/   OrthoFinder's tables (per-group folders already packed in per_group_files.tar.gz)
#   diamond/                        DIAMOND evidence between members (the pair evidence in homologs.sqlite)
#   input/                          the protein FASTAs OrthoFinder compared (one per gene, MOOP gene IDs)
#   homologs.sqlite                 the file MOOP got from these results
#   members.tsv clade.tsv gene_protein.tsv outgroups.tsv species_tree.nwk   (those the run has)
#   provenance/                     the run's *.sbatch scripts and *.log files
#   README.md                       written last, after the checks: a clade with README.md is done
# Checks: file count and bytes of results/, diamond/, input/ match the run folder; homologs.sqlite is identical.
# A clade whose README.md exists is skipped (FORCE=1 redoes it).
set -uo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# settings: -c/--conf FILE, else ./orthofinder.conf (lib/conf.sh)
source "$HERE/lib/conf.sh"; find_conf orthofinder.conf "$@"; set -- "${ARGS[@]}"
# shellcheck disable=SC1090
source "$CONF"
[ -n "${OF_ARCHIVE:-}" ] || { echo "ERROR: OF_ARCHIVE not set in $CONF" >&2; exit 1; }
VERSION=$(git -C "$HERE" describe --tags --always --dirty 2>/dev/null || echo unknown)

usage() { sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }

CLADES=()
case "${1:-}" in
  --all) for f in "$OF_ROOT"/*/clade.tsv; do [ -e "$f" ] && CLADES+=("$(basename "$(dirname "$f")")"); done ;;
  ''|-*) usage ;;
  *) CLADES=("$@") ;;
esac

## one meta value from a homologs.sqlite (python: sqlite3 CLI may be missing on compute nodes)
meta() {
  python3 -I -c 'import sqlite3,sys
r=sqlite3.connect("file:"+sys.argv[1]+"?mode=ro",uri=True).execute("select value from meta where key=?",(sys.argv[2],)).fetchone()
print(r[0] if r else "")' "$1" "$2"
}
## "<files> <bytes>" of a folder, for comparing a copy with its source
count() { find "$1" -type f -printf '%s\n' | awk '{n++; b+=$1} END {print n+0, b+0}'; }

archive_one() {
  local clade=$1 src="$OF_ROOT/$1" dest="$OF_ARCHIVE/$1" sqlite="$MOOP_DATA/.clades/$1/homologs.sqlite"
  local results res_name d f problems=()
  [ -s "$src/clade.tsv" ] || { echo "$clade: FAILED, no run folder $src (clade.tsv)"; return 1; }
  if [ -e "$dest/README.md" ] && [ -z "${FORCE:-}" ]; then echo "$clade: already archived, skipped"; return 0; fi
  [ -s "$sqlite" ] || { echo "$clade: SKIPPED, not finished (no $sqlite)"; return 2; }
  # meta.results is "<clade>/Results_<date>_<job>"; the folder itself is <run folder>/results/Results_<date>_<job>
  results=$(meta "$sqlite" results)
  res_name=$(basename "$results")
  [ "$(dirname "$results")" = "$clade" ] || { echo "$clade: FAILED, homologs.sqlite was built from '$results', not this clade"; return 1; }
  [ -d "$src/results/$res_name" ] \
    || { echo "$clade: FAILED, results folder $src/results/$res_name (homologs.sqlite meta.results) not found"; return 1; }

  rm -f "$dest/README.md"
  mkdir -p "$dest/results" "$dest/provenance" || { echo "$clade: FAILED, cannot make $dest"; return 1; }
  rsync -a "$src/results/$res_name/" "$dest/results/$res_name/" || { echo "$clade: FAILED, rsync results"; return 1; }
  for d in diamond input; do
    [ -d "$src/$d" ] || { echo "$clade: FAILED, no $d/ in run folder"; return 1; }
    rsync -a "$src/$d/" "$dest/$d/" || { echo "$clade: FAILED, rsync $d"; return 1; }
  done
  cp -p "$sqlite" "$dest/homologs.sqlite" || { echo "$clade: FAILED, copy homologs.sqlite"; return 1; }
  for f in members.tsv clade.tsv gene_protein.tsv outgroups.tsv species_tree.nwk; do
    [ -e "$src/$f" ] && { cp -p "$src/$f" "$dest/" || { echo "$clade: FAILED, copy $f"; return 1; }; }
  done
  for f in "$src"/*.sbatch "$src"/*.log; do [ -e "$f" ] && cp -p "$f" "$dest/provenance/"; done

  ## checks
  [ "$(count "$src/results/$res_name")" = "$(count "$dest/results/$res_name")" ] || problems+=("results differ (files/bytes)")
  for d in diamond input; do [ "$(count "$src/$d")" = "$(count "$dest/$d")" ] || problems+=("$d/ differs (files/bytes)"); done
  cmp -s "$sqlite" "$dest/homologs.sqlite" || problems+=("homologs.sqlite differs")
  if [ ${#problems[@]} -gt 0 ]; then printf '%s: FAILED CHECK: %s\n' "$clade" "${problems[@]}"; return 1; fi

  write_readme "$clade" "$src" "$dest" "$res_name" "$dest/homologs.sqlite"
  echo "$clade: archived ($(du -sh "$dest" | cut -f1))"
}

write_readme() {
  local clade=$1 src=$2 dest=$3 res_name=$4 sqlite=$5
  local label taxon taxon_name fmt of_version job started finished
  label=$(awk -F'\t' '$1=="label"{print $2}' "$src/clade.tsv")
  taxon=$(awk -F'\t' '$1=="taxon_id"{print $2}' "$src/clade.tsv")
  taxon_name=$(awk -F'\t' '$1=="taxon_name"{print $2}' "$src/clade.tsv")
  fmt=$(meta "$sqlite" format)
  # OrthoFinder's Log.txt: "<date> <time> : Started OrthoFinder version 3.1.2"
  local log="$dest/results/$res_name/Log.txt"
  of_version=$(sed -n 's/.*Started OrthoFinder version \([0-9.]*\).*/\1/p' "$log" 2>/dev/null | head -1)
  started=$(sed -n 's/^\([0-9-]* [0-9:]*\) : Started OrthoFinder.*/\1/p' "$log" 2>/dev/null | head -1)
  finished=$(stat -c '%y' "$log" 2>/dev/null | cut -c1-16)
  job=$(grep -o '[0-9]\{6,\}$' <<< "$res_name")
  # older results folders have no job id in their name: take it from the run's orthofinder_<job>.log
  [ -n "$job" ] || job=$(ls "$src"/orthofinder_*.log 2>/dev/null | grep -o "[0-9]\{6,\}" | tail -1)
  {
    echo "# OrthoFinder clade run: $clade"
    echo
    echo "Copied here $(date '+%F %H:%M') by moop-orthofinder archive_clade_runs.sh (moop-orthofinder $VERSION)."
    echo
    echo "| | |"
    echo "|---|---|"
    echo "| Clade | ${label:-$clade}; NCBI taxon ${taxon:--} (${taxon_name:--}) |"
    echo "| Run folder (source) | \`$(readlink -f "$src")\` |"
    echo "| Results folder | \`results/$res_name\` (the one homologs.sqlite was built from) |"
    echo "| OrthoFinder | ${of_version:--} |"
    echo "| Slurm job | ${job:--} |"
    echo "| OrthoFinder started | ${started:--} |"
    echo "| OrthoFinder log last changed | ${finished:--} |"
    echo "| MOOP file | homologs.sqlite, format ${fmt:--}; shipped to the site as organisms/.clades/$clade/ |"
    echo
    echo "## Members"
    echo
    echo "One gene set per organism; one protein per gene (the longest), MOOP gene IDs. md5 = the protein FASTA the input came from."
    echo
    echo "| Member | Gene set | Chosen by | Genes | Source md5 |"
    echo "|---|---|---|---|---|"
    awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next}
      {printf "| %s | %s | %s | %s | %s |\n", $c["member"], $c["gene_set"], $c["chosen_by"], $c["genes"], $c["protein_fasta_md5"]}' "$src/members.tsv"
    if [ -s "$src/outgroups.tsv" ]; then
      echo
      echo "Outgroups (in the OrthoFinder run, to root gene trees; not in homologs.sqlite): $(awk -F'\t' 'NR>1{printf "%s%s", s, $1; s=", "}' "$src/outgroups.tsv")"
    fi
    echo
    echo "## Files"
    echo
    echo "- \`results/$res_name/\`: OrthoFinder output. The one-file-per-orthogroup folders are in \`per_group_files.tar.gz\`."
    echo "- \`diamond/\`: DIAMOND evidence between members (\`run_clade_diamond.sh\`), the pair evidence in homologs.sqlite."
    echo "- \`input/\`: the protein FASTAs OrthoFinder compared."
    echo "- \`homologs.sqlite\`: what MOOP got (\`build_clade_homologs.py\`; format: docs/CLADE_HOMOLOGS_FORMAT.md in the MOOP website repository)."
    echo "- \`members.tsv\`, \`gene_protein.tsv\`, \`clade.tsv\`, \`outgroups.tsv\`, \`species_tree.nwk\`: run setup (\`make_clade_set.py\`)."
    echo "- \`provenance/\`: the run's sbatch scripts and logs."
    echo
    echo "Code: moop-orthofinder (github.com/MOOPGDB/moop-orthofinder) from 2026-12-16; before that srobb1/moop"
    echo "config/orthofinder. Method and settings: moop-orthofinder README.md."
  } > "$dest/README.md"
}

n_ok=0; failed=()
for clade in "${CLADES[@]}"; do
  archive_one "$clade"; rc=$?
  if [ $rc -eq 1 ]; then failed+=("$clade"); else n_ok=$((n_ok+1)); fi
done
echo "== done: $n_ok archived or skipped, ${#failed[@]} failed"
[ ${#failed[@]} -eq 0 ] || printf '   %s\n' "${failed[@]}"
[ ${#failed[@]} -eq 0 ]

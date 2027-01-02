#!/usr/bin/env bash
# Run in Git Bash after R prints PASS. Only these scripts and the named results
# go to clean. No input raster or full-resolution output raster is added.
set -euo pipefail
cd "$(dirname "$0")/.."
root="$(pwd -W 2>/dev/null || pwd -P)"
git_project() { git -c "safe.directory=$root" "$@"; }
fail() { printf 'Stopped: %s\n' "$*" >&2; exit 1; }
[[ -z "$(git_project rev-parse --show-prefix)" ]] || fail "Run from the ecoChina2 repository."
[[ "$(git_project branch --show-current)" == clean ]] || fail "Expected clean. No branch was changed."
for opt in '--all' '--push --all'; do
  url=$(git_project remote get-url $opt origin)
  url=${url%/}
  case "${url%.git}" in
    https://github.com/gingerlolipop/ecoChina2|git@github.com:gingerlolipop/ecoChina2|ssh://git@github.com/gingerlolipop/ecoChina2) ;;
    *) fail "Expected a single GitHub origin for gingerlolipop/ecoChina2. Check git remote -v." ;;
  esac
done
src=script/EcoChina2_niche_novelty.R
out=figures/niche_novelty
files=("$src" script/push_niche_novelty.sh)
for name in Niche_novelty.pdf Niche_novelty.png national.csv by_zone.csv by_reference_match_count.csv paired_by_threshold.csv novelty_bounds.csv map_key.csv SUCCESS.txt; do
  files+=("$out/$name")
done
for file in "${files[@]}"; do
  [[ -s "$file" && ! -L "$file" ]] || fail "Missing or empty: $file. R must finish with PASS."
done
grep -q '^PASS: paired climate and soil checks' "$out/SUCCESS.txt" || fail "No paired results."
grep -q '^Cells: 12374320' "$out/SUCCESS.txt" || fail "Unexpected analysis grid."
grep -q '^Area_km2: 8487854.50' "$out/SUCCESS.txt" || fail "Unexpected analysis area."
[[ ! "$src" -nt "$out/SUCCESS.txt" ]] || fail "R code is newer than the paired output. Rerun it first."
for path in figures/soil_overlay_checked/{common_grid_counts,coverage_by_zone,no_analogue}.csv; do
  [[ -s "$path" && ! "$path" -nt "$out/SUCCESS.txt" ]] || fail "Changed or missing input: $path. Check and rerun."
done
[[ "$(head -c 5 "$out/Niche_novelty.pdf")" == %PDF- ]] || fail "Invalid PDF."
[[ "$(head -c 4 "$out/Niche_novelty.png")" == $'\x89PNG' ]] || fail "Invalid PNG."
check_rows() {
  awk -v n="$2" 'END {exit (NR != n+1)}' "$out/$1.csv" || fail "Unexpected row count in $1.csv."
}
check_rows national 6
check_rows by_zone 318
check_rows by_reference_match_count 24
check_rows paired_by_threshold 2268
check_rows novelty_bounds 2268
check_rows map_key 5
awk -F, 'NR>1 && ($3!="\"All\"" || $4+$5+$6+$7+$8!=12374320 || $14<8487854.49 || $14>8487854.51 || $17<=0 || $18<0 || $18>100) {exit 1}' "$out/national.csv" ||
  fail "National control totals did not match the working paper."
git_project fetch --no-tags origin refs/heads/clean
base=$(git_project rev-parse FETCH_HEAD)
git_project merge-base --is-ancestor "$base" HEAD || fail "Remote clean has changed. Review before integrating."
msg="Partition newly unmatched ecotype niches on paired complete cells"
if [[ "$(git_project rev-parse HEAD)" != "$base" ]]; then
  [[ "$(git_project rev-list --count "$base"..HEAD)" == 1 && "$(git_project log -1 --format=%s)" == "$msg" ]] ||
    fail "Other unpushed commits present. Review git log origin/clean..HEAD."
fi
check_changes() {
  local path file allowed
  while IFS= read -r path; do
    allowed=0
    for file in "${files[@]}"; do
      if [[ "$file" == "$path" ]]; then allowed=1; break; fi
    done
    [[ "$allowed" == 1 ]] || fail "Unexpected change in local history: $path"
  done < <(git_project diff --no-renames --name-only "$base" HEAD)
}
check_changes
git_project add -- "${files[@]}"
git_project diff --cached --stat -- "${files[@]}"
if ! git_project diff --cached --quiet -- "${files[@]}"; then
  git_project commit --only -m "$msg" -- "${files[@]}"
fi
check_changes
git_project -c push.followTags=false push origin HEAD:refs/heads/clean
git_project log -1 --oneline
printf '%s\n' 'Done. Pushed the two scripts and checked outputs only.'

#!/usr/bin/env bash
# Run in Git Bash after EcoChina2_Figures6_8.R prints PASS. Only the two figures and their supporting files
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
fig=figures/soil_ecotypes
src=script/EcoChina2_Figures6_8.R
sp=figures/six_species
files=("$src" script/push_figures6_8.sh "$fig"/{Novel_ecosystem_niches_soil.pdf,Novel_ecosystem_niches_soil.png,FIGURES_6_8_OK.txt,Table6_rows.tex,Table6_area_pct.csv,Table7_vegetation.csv,Table7_rows.tex,Figure6D_rows.tex,Figure6D_areas.csv} "$sp"/{Source_niche_change.pdf,Source_niche_change.png,Figure8a_net_change.csv,Figure8b_mean_sources.csv})
for file in "${files[@]}"; do
  [[ -s "$file" && ! -L "$file" ]] || fail "Missing or empty: $file. Finish the R script first."
done
grep -q '^PASS: Figures 6 and 8 and Tables 6-7' "$fig/FIGURES_6_8_OK.txt" || fail "Run the R script before pushing."
grep -q '#1A1A1A #A36B31 #7E7E7E #EBEBE9' "$fig/FIGURES_6_8_OK.txt" || fail "Unexpected colour version."
[[ "$(head -c 5 "$fig/Novel_ecosystem_niches_soil.pdf")" == %PDF- ]] || fail "Invalid PDF."
[[ "$(head -c 4 "$fig/Novel_ecosystem_niches_soil.png")" == $'\x89PNG' ]] || fail "Invalid PNG."
awk 'END {exit NR!=8}' "$fig/Table6_area_pct.csv" || fail "Expected 7 rows and a header."
awk 'END {exit NR!=7}' "$fig/Table6_rows.tex" || fail "Expected seven Table 6 rows."
awk 'END {exit NR!=11}' "$fig/Table7_vegetation.csv" || fail "Expected ten Table 7 rows and a header."
awk 'END {exit NR!=11}' "$fig/Table7_rows.tex" || fail "Expected nine rows, a rule and a forest comparison."
if grep -q "^Z19 " "$fig/Table7_rows.tex" || ! grep -q "^Z30 " "$fig/Table7_rows.tex"; then fail "Check the Table 7 selection."; fi
[[ ! "$src" -nt "$fig/FIGURES_6_8_OK.txt" ]] || fail "Re-run the R script."
awk 'END {exit NR!=5}' "$fig/Figure6D_areas.csv" || fail "Expected four zone/scenario rows plus one header."
awk 'END {exit NR!=4}' "$fig/Figure6D_rows.tex" || fail "Expected four rows in Figure 6D."
awk 'END {exit NR!=63}' "$sp/Figure8a_net_change.csv" || fail "Expected 62 combinations."
awk 'END {exit NR!=7}' "$sp/Figure8b_mean_sources.csv" || fail "Expected six species."
[[ "$(head -c 5 "$sp/Source_niche_change.pdf")" == %PDF- ]] || fail "Check Figure 8."
grep -q "^Figure 8 palette: apricot to ochre" "$fig/FIGURES_6_8_OK.txt" || fail "Re-run the revised plotting script."
git_project fetch --no-tags origin refs/heads/clean
base=$(git_project rev-parse FETCH_HEAD)
git_project merge-base --is-ancestor "$base" HEAD || fail "Remote clean has changed. Review before integrating."
msg="Use brown for soil constraints in Figure 6 and simplify the Figure 8 heatmap"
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
echo "Done. Pushed Figures 6 and 8, Tables 6-7 and the two scripts to clean."

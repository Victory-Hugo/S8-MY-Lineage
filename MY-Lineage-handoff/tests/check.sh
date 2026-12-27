#!/usr/bin/env bash
# Only compile and launch C++ checks. No script-based topology or score logic.
set -euo pipefail
if [[ $# -ne 0 && $# -ne 2 ]]; then
    echo 'usage: bash tests/check.sh [PATH_TO_MY_LINEAGE NEW_OUTPUT_DIR]' >&2
    exit 2
fi
if [[ $# -eq 2 ]]; then
    product="$(realpath -- "$1")"
    output="$(realpath -m -- "$2")"
    [[ -x "$product" && ! -e "$output" ]] || { echo 'Need executable and unused output path.' >&2; exit 2; }
    mkdir -p -- "$output"
fi
cd -- "$(dirname -- "$0")"
temp_dir="$(mktemp -d)"
trap 'rm -rf -- "$temp_dir"' EXIT
for target in check_quartets verify_topology; do
    "${CXX:-c++}" -std=c++20 -O2 -Wall -Wextra -pedantic -Werror "reference/$target.cpp" -o "$temp_dir/$target"
done
"$temp_dir/check_quartets" tiny/quartets-625.tsv
function check_tree_pair {
    "$temp_dir/verify_topology" --ids "$1" --backbone "$2" --primary "$3" --collapsed "$4" --mode "$5"
}
function expect_constraint_failure {
    local status=0
    check_tree_pair "$@" > "$temp_dir/rejection" || status=$?
    cat "$temp_dir/rejection"
    [[ "$status" -eq 1 ]] || { echo "Expected constraint violation, got $status" >&2; exit 1; }
}
check_tree_pair tiny/six.ids tiny/quartet.nwk tiny/chain.nwk tiny/keep-one.nwk exact
expect_constraint_failure tiny/six.ids tiny/quartet.nwk tiny/chain.nwk tiny/drop-all.nwk refine
check_tree_pair tiny/six.ids tiny/star.nwk tiny/strict.nwk tiny/strict.nwk exact
check_tree_pair tiny/six.ids tiny/star.nwk tiny/refined.nwk tiny/refined.nwk refine
expect_constraint_failure tiny/six.ids tiny/star.nwk tiny/refined.nwk tiny/refined.nwk exact
for mode in refine exact; do
    check_tree_pair spr/all.ids spr/old.nwk spr/start.nwk spr/start.nwk "$mode"
    check_tree_pair spr/all.ids spr/old.nwk spr/legal.nwk spr/legal.nwk "$mode"
    expect_constraint_failure spr/all.ids spr/old.nwk spr/illegal.nwk spr/illegal.nwk "$mode"
done
check_tree_pair spr/all.ids spr/soft.nwk spr/illegal.nwk spr/illegal.nwk refine
for case_name in twins mixed; do
    d="$case_name"
    check_tree_pair "$d/all.ids" "$d/old.nwk" "$d/truth.nwk" "$d/truth.nwk" exact
    expect_constraint_failure "$d/all.ids" "$d/old.nwk" "$d/invalid_swap.nwk" "$d/invalid_swap.nwk" exact
    grep -q 'primary_missing=22 ' "$temp_dir/rejection"
    grep -q 'collapsed_missing=22 ' "$temp_dir/rejection"
done
echo 'PASS fixture checks (FAIL lines above are intentional negative controls).'
if [[ $# -eq 0 ]]; then echo 'No MY-Lineage executable was run.'; exit 0; fi

function run_case {
    local dest="$output/$1"
    local data="$2"
    local ids="$3"
    local old="$4"
    local mode="$5"
    local args=(-i "$data" -o "$dest" --seed 20261226 -t 1)
    local verify_args=(--ids "$ids" --primary "$dest/primary.nwk" --collapsed "$dest/collapsed.nwk")
    if [[ "$old" != "-" ]]; then
        args+=(-g "$old" --backbone-mode "$mode")
        verify_args+=(--backbone "$old" --mode "$mode")
    fi
    "$product" "${args[@]}"
    for file in primary.nwk collapsed.nwk edges.tsv samples.tsv constraints.tsv run.json; do
        [[ -s "$dest/$file" ]] || { echo "Empty or missing $dest/$file" >&2; exit 1; }
    done
    "$temp_dir/verify_topology" "${verify_args[@]}"
}
for case_name in positive tie conflict; do
    run_case "$case_name-locked" "tiny/$case_name.fa" tiny/four.ids tiny/quartet.nwk exact
    run_case "$case_name-free" "tiny/$case_name.fa" tiny/four.ids - refine
done
for input in paired.fa paired.vcf ambiguous.fa; do
    run_case "$input" "tiny/$input" tiny/six.ids - refine
done
run_case strict tiny/strict-data.fa tiny/six.ids tiny/star.nwk exact
run_case refine tiny/strict-data.fa tiny/six.ids tiny/star.nwk refine
for bad in bad-index bad-contig; do
    status=0
    "$product" -i "tiny/$bad.vcf" -o "$output/$bad" || status=$?
    [[ "$status" -eq 2 && ! -e "$output/$bad/run.json" ]] || { echo "Invalid failure handling for $bad" >&2; exit 1; }
done
for d in twins mixed; do
    for fmt in fa vcf; do
        run_case "$d-$fmt" "$d/all.$fmt.gz" "$d/all.ids" "$d/old.nwk" refine
        check_tree_pair "$d/all.ids" "$d/truth.nwk" "$output/$d-$fmt/primary.nwk" "$output/$d-$fmt/collapsed.nwk" exact
    done
done
echo 'PASS product structural checks. Run the C++ score, evidence, search and performance tests separately.'

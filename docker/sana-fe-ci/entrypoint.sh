#!/usr/bin/env bash
# Runs the tests/ flow on a private copy of the repository, prints one summary,
# and saves all logs to /out. Exits non-zero if any check fails.
set -uo pipefail

SRC=/src
WORK=/work/sana-fe   # .clang-tidy header filters expect a "sana-fe" directory
OUT=/out

git config --global --add safe.directory '*'

# Copy tracked and untracked (not ignored) files, so uncommitted edits are
# tested but host build directories and CMake caches are left behind.
mkdir -p "$WORK"
(cd "$SRC" && { git ls-files -z -co --exclude-standard |
        while IFS= read -r -d '' f; do
            [ -e "$f" ] && printf '%s\0' "$f"
        done; printf '.git\0'; } |
    tar --null -T - -cf -) | tar -xf - -C "$WORK" || exit 2
cd "$WORK" || exit 2

stamp="$(date +%Y%m%d-%H%M%S)-$(git rev-parse --short HEAD)"
results="$OUT/docker-$stamp"
mkdir -p "$results"
# Hand results back to the repository owner, even if the run is interrupted
trap 'chown -R "$(stat -c %u:%g "$SRC")" "$OUT"' EXIT

# check_perf.rb expects ./sim in the repository root, but no check installs it
echo "Building ./sim for the performance check..."
{ cmake -S . -B build_perf -DPYTHON_BUILD_ENABLED=OFF &&
    cmake --build build_perf --parallel "$(nproc)" &&
    cmake --install build_perf; } > "$results/perf_sim_build.log" 2>&1 ||
    echo "WARNING: could not build ./sim (see perf_sim_build.log)"

ruby tests/ci/run.rb 2>&1 | tee "$results/ci_console.log"

echo "-------------------------------"
echo "Running coverage (tests/check_coverage.sh)..."
(cd tests && bash check_coverage.sh) > "$results/coverage.log" 2>&1
coverage_rc=$?

cp -r logs/commit-*/*.log logs/commit-*/*.txt "$results/" 2>/dev/null
cp build/Testing/Temporary/LastDynamicAnalysis_*.log "$results/" 2>/dev/null
cp tests/build/coverage*.html tests/build/coverage*.css "$results/" 2>/dev/null

# run.rb always exits 0, so results are read from its console output
failed=0
report() { # name, pass regex, fail regex
    local status="ERROR (no result)"
    if grep -Eq "$3" "$results/ci_console.log"; then
        status="FAIL"
    elif grep -Eq "$2" "$results/ci_console.log"; then
        status="PASS"
    fi
    [ "$status" = PASS ] || failed=1
    printf '  %-22s %s\n' "$1" "$status"
}

summary() {
    echo "SANA-FE CI summary ($stamp)"
    for c in GCC Clang; do
        report "$c simulator build" "^\[$c\] Simulator build: PASS" \
            "^\[$c\] Simulator build: FAIL"
        report "$c Python build" "^\[$c\] Python build: PASS" \
            "^\[$c\] Python build: FAIL"
    done
    printf '  %-22s %s\n' "MSVC build" "SKIPPED (needs a Windows host)"
    report "clang-format" "^Format Check: PASS" "^Format Check: FAIL"
    report "clang-tidy" "^Tidy Check: PASS" "^Tidy Check: FAIL"
    report "cppcheck" "^CPPCheck: PASS" "^CPPCheck: FAIL"
    report "Unit tests + Valgrind" "Dynamic Tests: PASS" "Dynamic Tests: FAIL"
    report "Python tests" "^Python Test: PASS" "Python Test: FAIL"
    # check_perf.rb calls a runtime change a warning, so it is not fatal here
    local perf
    perf="$(grep -Eo '^Performance Check: (PASS|WARNING|Baseline)' \
        "$results/ci_console.log" | awk '{print $3}')"
    [ -n "$perf" ] || failed=1
    printf '  %-22s %s\n' "Performance" "${perf:-ERROR (no result)}"
    if [ "$coverage_rc" -eq 0 ]; then
        printf '  %-22s %s\n' "Coverage" "PASS"
    else
        printf '  %-22s %s\n' "Coverage" "FAIL (exit $coverage_rc)"
        failed=1
    fi
    echo "Logs: logs/docker-$stamp/"
}

echo "==============================="
summary > "$results/summary.txt"
# summary() ran in this shell, so $failed reflects its results
cat "$results/summary.txt"
exit "$failed"

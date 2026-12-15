#!/bin/sh
# End-to-end replay from the supplied sources. Never disable assertions.
set -eu
cd "$(dirname "$0")"
export LC_ALL=C
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
for name in classify catalogue direct paired single challenge
do
    "${CXX:-c++}" -O3 -std=c++17 -Wall -Wextra -Wpedantic "$@" "$name.cpp" -o "$work/$name"
done
"$work/classify" >"$work/roots"
cmp "$work/roots" roots.txt
"$work/catalogue" <roots.txt
for name in direct paired
do
    "$work/$name" "$work/$name.pass" <roots.txt >"$work/$name.count"
    sort "$work/$name.pass" >"$work/$name.sorted"
done
"$work/single" <roots.txt
cmp "$work/direct.count" "$work/paired.count"
cmp "$work/direct.sorted" "$work/paired.sorted"
cmp "$work/direct.count" histogram.txt
cmp "$work/direct.sorted" survivors.txt
python3 -B incidence.py "$work/paired.sorted" >"$work/incidence"
cmp "$work/incidence" incidence.json
cat "$work/incidence"
python3 -B witness.py example228.json
"$work/challenge"
echo 'All checks passed'

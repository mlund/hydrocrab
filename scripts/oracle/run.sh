#!/usr/bin/env bash
# Run the original HYDROPRO 10 binary on each case directory (hydropro.dat + PDB) to produce
# reference output. Needs Docker and the binary in reference/original (not distributed).
#
# Why the fake /proc/cpuinfo: the binary's bundled Intel OpenMP runtime parses cpuinfo on
# first use and loops forever on the arm64 format seen under qemu emulation.
set -euo pipefail

root=$(cd "$(dirname "$0")/../.." && pwd)
exe="$root/reference/original/hydropro10-lnx.exe"
cpuinfo="$(dirname "$0")/cpuinfo-x86"
[[ -f "$exe" ]] || { echo "missing $exe" >&2; exit 1; }

for case in "$@"; do
    cp "$exe" "$case/" && chmod +x "$case/hydropro10-lnx.exe"
    docker run --rm --platform linux/386 \
        -v "$(cd "$(dirname "$cpuinfo")" && pwd)/cpuinfo-x86:/proc/cpuinfo:ro" \
        -v "$(cd "$case" && pwd):/w" -w /w \
        i386/debian:bullseye-slim ./hydropro10-lnx.exe > "$case/run.log" 2>&1
    rm "$case/hydropro10-lnx.exe"
done

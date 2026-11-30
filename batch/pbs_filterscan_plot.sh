#!/bin/bash
#PBS -N filterscan_plot
#PBS -j oe
set -eo pipefail
source "${MADMAX_ROOT:-$PBS_O_WORKDIR}/batch/config.sh"
cd "$MADMAX_ROOT"
"$JULIA" --project="$MADMAX_ROOT/plots" -t 4 plots/scripts/plot_filter_scan.jl

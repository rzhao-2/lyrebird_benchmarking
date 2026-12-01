#!/bin/bash
# Run the Lyrebird part of one benchmark, regenerating its output_lyrebird directory.
#
# Usage: ./run_lyrebird_benchmarks.sh <benchmark_dir> [cores] [lyrebird_tools] [extra snakemake args...]
#   e.g. ./run_lyrebird_benchmarks.sh 3_known_strains_marine 16
#        ./run_lyrebird_benchmarks.sh 3_known_strains_marine 16 lyrebird,lyrebird_weebill
#
# lyrebird_tools is a comma-separated list of Lyrebird versions defined in the
# Snakefiles (LYREBIRD_COMMANDS): lyrebird (singlem 0.19.0, the baseline) and
# lyrebird_weebill (the singlem lyrebird_weebill branch). Each writes to
# output_<tool>/, and only the output directories of the chosen tools are
# regenerated. Simulated reads in local_reads/ are reused when present.
#
# Each lyrebird run uses 1 thread (config-1threads.yaml); <cores> controls how
# many samples are processed concurrently.
set -euo pipefail

bench=${1:?benchmark directory required}
cores=${2:-8}
lyrebird_tools=${3:-lyrebird}
shift $(( $# >= 3 ? 3 : $# ))

repo=$(cd "$(dirname "$0")" && pwd)
cd "$repo/$bench"

# Benchmarks 4 and 6 also contain other tools; only build the lyrebird outputs
case "$bench" in
    4_known_species_marine|6_novel_species_1_component) target=all_lyrebird ;;
    *) target=all ;;
esac

# Install all pixi environments up front so parallel snakemake jobs don't race to create them
pixi install --manifest-path "$repo/pixi.toml" --frozen --all

for tool in ${lyrebird_tools//,/ }; do
    rm -rf "output_$tool" "benchmarks/$tool"
done
mkdir -p logs
PYTHONPATH=.. pixi run --manifest-path "$repo/pixi.toml" --frozen \
    snakemake "$target" -c "$cores" --rerun-incomplete --configfile config-1threads.yaml --config lyrebird_tools="$lyrebird_tools" "$@" \
    2>&1 | tee "logs/snakemake_lyrebird_$(date +%Y%m%d_%H%M%S).log"

#!/bin/bash
# UV-based performance profiling
set -euo pipefail

# Source common utilities
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/_common.sh"

# Setup environment
setup_environment

print_status "INFO" "Performance profiling with UV..."
case "${1:-help}" in
    "cpu")
        shift
        mkdir -p output/profiles
        if [[ ${1:-} == python || ${1:-} == python3 ]]; then
            shift
        fi
        if (( $# == 0 )); then
            set -- -m metainformant --version
        fi
        uv run --no-sync python -m cProfile -o output/profiles/cpu_profile.stats "$@"
        print_status "OK" "CPU profile saved to output/profiles/cpu_profile.stats"
        ;;
    "memory")
        shift
        if (( $# == 0 )); then
            echo "Specify a Python script for memory profiling" >&2
            exit 2
        fi
        mkdir -p output/profiles
        uv run --no-sync --with memory-profiler==0.61.0 mprof run --exit-code --nopython \
            -o output/profiles/memory.dat python "${@}"
        ;;
    "benchmark")
        print_status "INFO" "Running performance benchmarks..."
        shift
        mkdir -p output/benchmarks
        if (( $# == 0 )); then
            set -- tests/perf/bench_runtime.py
        fi
        uv run --no-sync --with pytest-benchmark==5.3.1 python -m pytest "$@" --benchmark-only --benchmark-json=output/benchmarks/results.json
        ;;
    *)
        echo "Usage: $0 [cpu|memory|benchmark] [command...]"
        echo "Examples:"
        echo "  $0 cpu                            # Profile the package version command"
        echo "  $0 cpu -m metainformant --version"
        echo "  $0 cpu scripts/check_manuscript.py"
        echo "  $0 memory scripts/check_manuscript.py"
        echo "  $0 benchmark"
        ;;
esac

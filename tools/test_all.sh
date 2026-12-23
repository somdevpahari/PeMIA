#!/usr/bin/env bash
set -euo pipefail
case "${1:-}" in ""|--full) ;; *) echo "usage: bash tools/test_all.sh [--full]" >&2; exit 2 ;; esac
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
if [ "${1:-}" = "--full" ]; then
    python3 -c 'import MDAnalysis, MDAnalysisTests; from MDAnalysisTests.datafiles import TPR, XTC; print(MDAnalysis.__version__)'
    export A1_RUN_SLOW_INTEGRATION=1
fi
python3 tools/check_release.py 1.4.0
python3 run_tests.py
for v in 1.1.0 1.3.3; do
    python3 tools/check_release.py "$v"
    (cd "production/$v" && python3 run_tests.py)
done
if [ "${1:-}" = "--full" ]; then
    python3 standalone/test_relaxation_rev2.py
    python3 tools/test_demo.py -v
fi
python3 -B selection/test_cluster.py

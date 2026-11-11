#!/usr/bin/env bash
# Execute from the deployed source tree. All writes stay in the project root.
set -euo pipefail
PROJECT=/data/linzishu/spatialmapkit
export XDG_CACHE_HOME="$PROJECT/cache"
export PIP_CACHE_DIR="$PROJECT/cache/pip"
export UV_CACHE_DIR="$PROJECT/cache/uv"
export TMPDIR="$PROJECT/tmp"
export TEMP="$TMPDIR"
export TMP="$TMPDIR"
export PYTHONDONTWRITEBYTECODE=1
export PYTHONNOUSERSITE=1
export MPLCONFIGDIR="$PROJECT/cache/matplotlib"
export NUMBA_CACHE_DIR="$PROJECT/cache/numba"
export HF_HOME="$PROJECT/cache/huggingface"
export TORCH_HOME="$PROJECT/cache/torch"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
mkdir -p "$PIP_CACHE_DIR" "$TMPDIR" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" "$HF_HOME" "$TORCH_HOME"
cd "$PROJECT/source"
if [ ! -e "$PROJECT/runtime/core-py312" ]; then
  python3 -m venv --system-site-packages "$PROJECT/runtime/core-py312"
fi
PYTHON="$PROJECT/runtime/core-py312/bin/python"
"$PYTHON" -m pip install --no-deps --no-build-isolation -e "$PROJECT/source"
"$PYTHON" -m spatialmapkit methods
"$PYTHON" -m pip list --format=json > "$PROJECT/runtime/core-py312/installed-packages.json"

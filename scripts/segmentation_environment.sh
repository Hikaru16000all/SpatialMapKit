#!/usr/bin/env bash
set -euo pipefail
PROJECT=/data/linzishu/spatialmapkit
RUNTIME_NAME="${SPATIALMAPKIT_SEGMENTATION_RUNTIME_NAME:-segmentation-py312-v2}"
case "$RUNTIME_NAME" in
  *[!A-Za-z0-9_-]*|'')
    echo "invalid segmentation runtime name: $RUNTIME_NAME" >&2
    exit 2
    ;;
esac
export XDG_CACHE_HOME="$PROJECT/cache" PIP_CACHE_DIR="$PROJECT/cache/pip"
export TMPDIR="$PROJECT/tmp" TEMP="$PROJECT/tmp" TMP="$PROJECT/tmp"
export KERAS_HOME="$PROJECT/cache/keras" MPLCONFIGDIR="$PROJECT/cache/matplotlib"
export NUMBA_CACHE_DIR="$PROJECT/cache/numba" TFHUB_CACHE_DIR="$PROJECT/cache/tfhub"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 CUDA_VISIBLE_DEVICES=
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1
mkdir -p "$PIP_CACHE_DIR" "$TMPDIR" "$KERAS_HOME" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" "$TFHUB_CACHE_DIR"
cd "$PROJECT/source"
if [ ! -e "$PROJECT/runtime/$RUNTIME_NAME" ]; then
  python3 -m venv --system-site-packages "$PROJECT/runtime/$RUNTIME_NAME"
fi
PYTHON="$PROJECT/runtime/$RUNTIME_NAME/bin/python"
"$PYTHON" -m pip install --disable-pip-version-check --only-binary=tensorflow-cpu,stardist,cramjam,opencv-python \
  'numpy==1.26.4' 'scipy==1.13.1' 'anndata==0.11.1' 'psutil==7.0.0' \
  'opencv-python==4.10.0.84' 'scikit-image==0.24.0' 'tifffile==2026.3.3' 'fastparquet==2024.11.0' 'cramjam==2.9.0' \
  'tensorflow-cpu==2.18.0' 'stardist==0.9.2' 'csbdeep==0.8.2'
"$PYTHON" -m pip install --disable-pip-version-check --no-deps 'bin2cell==0.3.5'
"$PYTHON" -m pip install --disable-pip-version-check --no-deps --no-build-isolation -e "$PROJECT/source"
"$PYTHON" -c 'import tensorflow,stardist,bin2cell; print("segmentation_imports_passed",tensorflow.__version__,stardist.__version__,bin2cell.__version__)'
"$PYTHON" -m pip check
"$PYTHON" -m pip list --format=json > "$PROJECT/runtime/$RUNTIME_NAME/installed-packages.json"

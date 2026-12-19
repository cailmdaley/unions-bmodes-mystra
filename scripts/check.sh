#!/usr/bin/env bash
# Fast static verification checks (spec wiring, links, recipe flags, unit tests).
# Runs no Slurm or heavy numerical compute; safe on cluster login nodes.
set -euo pipefail

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

if python3 -c "import yaml" >/dev/null 2>&1; then
  PY_YAML=(python3)
elif uv run --offline --no-project --with pyyaml python -c "import yaml" >/dev/null 2>&1; then
  PY_YAML=(uv run --offline --no-project --with pyyaml python)
else
  PY_YAML=(uv run --no-project --with pyyaml python)
fi

if python3 -c "import yaml, numpy" >/dev/null 2>&1; then
  PY_NUMPY=(python3)
elif uv run --offline --no-project --with pyyaml --with numpy python -c "import yaml, numpy" >/dev/null 2>&1; then
  PY_NUMPY=(uv run --offline --no-project --with pyyaml --with numpy python)
else
  PY_NUMPY=(uv run --no-project --with pyyaml --with numpy python)
fi

status=0
for script in \
  tools/check_decisions.py \
  tools/check_links.py \
  tools/check_reachable.py \
  tools/check_recipe_flags.py \
  tools/check_report_links.py
do
  echo "==> $script"
  "${PY_YAML[@]}" "$script" || status=1
done

echo "==> tools unit tests"
"${PY_NUMPY[@]}" -m unittest discover -s tools -p 'test_*.py' || status=1

exit "$status"

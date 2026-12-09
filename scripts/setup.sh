#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
python_command="${PYTHON:-python3.12}"
if ! command -v "$python_command" >/dev/null 2>&1; then
  echo "Python 3.12 bulunamadı. PYTHON ile yürütülebilir dosyayı belirtin." >&2
  exit 1
fi
"$python_command" -I -c "import sys; assert sys.version_info[:2]==(3,12), 'Python 3.12 gerekli'"
if [[ ! -x .venv/bin/python ]]; then
  "$python_command" -I -m venv .venv
fi
.venv/bin/python -I -m pip install -r requirements.txt
.venv/bin/python -E scripts/setup_environment.py

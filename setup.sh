#!/usr/bin/env bash
# === Workspace tool: create the Python environment of this workspace (.venv) ===
# Purpose: install Python and the exact package versions of requirements.txt into the folder .venv, so that every
#          script of the paper runs as it did for draft V10, then check the result with tools/check_env.py.
# Method:  with uv (recommended) a Python 3.13 is fetched if the system has none, and the packages are installed
#          into .venv. Without uv the newest system Python of version 3.12 or later is used with venv and pip.
#          Nothing outside this folder is changed.
# Run:     bash setup.sh              create .venv, or update it after requirements.txt changed
#          bash setup.sh --recreate   delete .venv and build it again
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"

if [ "${1:-}" = "--recreate" ]; then
  echo "Deleting .venv"
  rm -rf .venv
fi

if command -v uv >/dev/null 2>&1; then
  echo "Using $(uv --version)"
  if [ ! -x .venv/bin/python ]; then
    uv venv --python 3.13 .venv           # downloads Python 3.13 into uv's cache if the system has none
  fi
  uv pip install --python .venv/bin/python -r requirements.txt
else
  PY=""
  for c in python3.13 python3.12 python3; do
    if command -v "$c" >/dev/null 2>&1 &&
       "$c" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 12) else 1)'; then
      PY="$c"
      break
    fi
  done
  if [ -z "$PY" ]; then
    cat <<'EOF'
No Python 3.12 or later was found on this computer.
The simplest remedy is uv, a small Python installer that fetches Python 3.13 by itself:

    curl -LsSf https://astral.sh/uv/install.sh | sh      (or: pipx install uv)

Open a new terminal afterwards and run   bash setup.sh   again.
EOF
    exit 1
  fi
  echo "Using $("$PY" --version) at $(command -v "$PY") (no uv found)"
  if [ ! -x .venv/bin/python ]; then
    if ! "$PY" -m venv .venv; then
      echo "The venv module is missing. On Debian or Ubuntu install it with:  sudo apt install python3-venv"
      exit 1
    fi
  fi
  .venv/bin/python -m pip install --upgrade pip
  .venv/bin/python -m pip install -r requirements.txt
fi

echo
# the two dill files in code/mod hold Python byte code; rebuild them if this Python cannot run them
.venv/bin/python tools/dill_files.py ensure
echo
echo "Checking the environment (about a minute)"
.venv/bin/python tools/check_env.py

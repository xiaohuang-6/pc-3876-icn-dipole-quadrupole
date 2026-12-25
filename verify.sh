#!/bin/sh
set -eu
PYTHONDONTWRITEBYTECODE=1 exec python3 "$(dirname "$0")/verify.py" "$@"

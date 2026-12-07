#!/bin/bash
set -euo pipefail
script_dir=$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
exec "${ED2_SCALE_PYTHON:-python3}" "$script_dir/lex_capacity_pbs.py" submit "$@"

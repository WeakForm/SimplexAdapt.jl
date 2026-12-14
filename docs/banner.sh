#!/bin/bash
# The banner of the README and the documentation: docs/src/assets/banner-light.png and banner-dark.png (or in $IMG),
# about 15 minutes on 4 threads for the flow and one per theme for the rendering.
# Needs gmsh, ParaView's pvpython (or $PVPYTHON) and a checkout of MicroFE.jl next to this repository (or $MICROFE).
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
MICROFE=${MICROFE:-$ROOT/../MicroFE.jl}
IMG=${IMG:-$ROOT/docs/src/assets}
PVPYTHON=${PVPYTHON:-pvpython}
export OUT=${OUT:-$(mktemp -d)}
JULIA_LOAD_PATH="$MICROFE/examples:$ROOT:@stdlib" julia --startup-file=no -t 4 "$ROOT/docs/banner.jl" </dev/null
for theme in light dark; do
    "$PVPYTHON" "$ROOT/docs/banner.py" "$OUT/final.vtu" "$IMG/banner-$theme.png" $theme </dev/null
done

#!/bin/bash
# The README banner: docs/img/banner-light.png and banner-dark.png (or in $IMG), about 2 minutes on 4 threads.
# Needs gmsh, ParaView's pvpython (or $PVPYTHON) and a checkout of MicroFE.jl next to this repository (or $MICROFE).
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
MICROFE=${MICROFE:-$ROOT/../MicroFE.jl}
IMG=${IMG:-$ROOT/docs/img}
PVPYTHON=${PVPYTHON:-pvpython}
export OUT=${OUT:-$(mktemp -d)}
JULIA_LOAD_PATH="$MICROFE/examples:$ROOT:@stdlib" julia --startup-file=no -t 4 "$ROOT/docs/banner.jl" </dev/null
for theme in light dark; do
    "$PVPYTHON" "$ROOT/docs/banner.py" "$OUT/final.vtu" "$IMG/banner-$theme.png" $theme \
        -4 42 0.2 3.5 1.6 3000 </dev/null
done

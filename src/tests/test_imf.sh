#!/bin/bash
# Builds and runs test_imf.c against src/stars/star_particle.c, outside the main build: small stand-ins replace
# allvars.h and proto.h, so neither MPI nor a Config.sh is needed. Needs GSL.
#
# Usage:  bash src/tests/test_imf.sh

set -euo pipefail

src=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

mkdir "$tmp/main" "$tmp/stars" "$tmp/tests"
cp "$src/stars/star_particle.c" "$src/stars/star_particle.h" "$tmp/stars/"
cp "$src/tests/test_imf.c" "$tmp/tests/"

cat > "$tmp/main/allvars.h" <<'EOF'
#pragma once
struct test_globals { int IMF, IMFPopIII; };
extern struct test_globals All;
#include "../stars/star_particle.h" /* the real header: star_particle.c gets it through the main headers */
EOF

cat > "$tmp/main/proto.h" <<'EOF'
#pragma once
double get_random_number_aux(void);
double imf_popii(double m);
double m_times_imf_popii(double m);
void setup_mass_bins(int imf_type);
void setup_imf_integrals(int imf_type);
EOF

${CC:-cc} -std=gnu11 -O2 -DSTAR_PARTICLES=0 $(gsl-config --cflags) "$tmp/tests/test_imf.c" "$tmp/stars/star_particle.c" \
  $(gsl-config --libs) -lm -o "$tmp/test_imf"
"$tmp/test_imf"

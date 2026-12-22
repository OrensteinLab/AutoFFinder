#!/usr/bin/env bash
#
# Run AutoFFinder over the human genome on the FPGA.
#
# ENGINE selects how:
#   relev      (default) ReLev generates candidates on the FPGA per chromosome
#              and PostAutoFFinder (Java) validates them. No candidate files
#              are read, so argument 13 is passed as "unused".
#   full-fpga  One kernel from the AutoFFinder-FPGA project generates and
#              validates candidates; its C++ host writes the same CSV rows.
#              More than three times faster; needs that project built (see
#              AUTOFFINDER_FPGA below). No Java is involved.
#
# Override any of the variables below from the environment, e.g.
#   MAX_EDITS=4 THREADS=16 ./experiment.sh
#   ENGINE=full-fpga ./experiment.sh
set -euo pipefail

ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

GENOME="${GENOME:-$ROOT/genome/hg38_only_chrs.fa}"
GUIDES="${GUIDES:-$ROOT/sgRNAs.txt}"
OUT_PREFIX="${OUT_PREFIX:-$ROOT/results/run}"

# The image built by `make -C ReLev/fpga automata xclbin`. It must come from the
# current kernel sources: older images either hang or ignore a changed guide
# set or edit distance after their first call (see the README).
XCLBIN="${XCLBIN:-$ROOT/ReLev/fpga/automata.hw.xclbin}"
NATIVE_LIB="${NATIVE_LIB:-$ROOT/ReLev/fpga/librelev_jni.so}"
XRT_SETUP="${XRT_SETUP:-/opt/xilinx/xrt/setup.sh}"

# Alignment parameters: maxE maxM maxMB maxB, then threads, then
# best-in-window and its window size, then the PAM and whether edits are
# allowed inside it.
MAX_EDITS="${MAX_EDITS:-6}"
MAX_MISMATCHES="${MAX_MISMATCHES:-6}"
MAX_MISMATCHES_BULGE="${MAX_MISMATCHES_BULGE:-4}"
MAX_BULGES="${MAX_BULGES:-2}"
THREADS="${THREADS:-32}"
BEST_IN_WINDOW="${BEST_IN_WINDOW:-false}"
WINDOW_SIZE="${WINDOW_SIZE:-50}"
PAM="${PAM:-NGG}"
ALLOW_PAM_EDITS="${ALLOW_PAM_EDITS:-false}"

# FpgaCandidateSource allocates a direct ByteBuffer about the size of each
# chromosome (~250 MB for chr1), so direct memory is sized separately.
JAVA_HEAP="${JAVA_HEAP:-32g}"
JAVA_DIRECT_MEM="${JAVA_DIRECT_MEM:-8g}"

ENGINE="${ENGINE:-relev}"
# Checkout of AutoFFinder-FPGA with `make host xo xclbin` done (full-fpga only).
AUTOFFINDER_FPGA="${AUTOFFINDER_FPGA:-$ROOT/../AutoFFinder-FPGA}"
FULL_FPGA_HOST="${FULL_FPGA_HOST:-$AUTOFFINDER_FPGA/build/af_host}"
FULL_FPGA_XCLBIN="${FULL_FPGA_XCLBIN:-$AUTOFFINDER_FPGA/build/autoffinder.hw.xclbin}"

if [[ "$ENGINE" == full-fpga ]]; then
    for required in "$GENOME" "$GUIDES" "$FULL_FPGA_XCLBIN" "$FULL_FPGA_HOST"; do
        if [[ ! -f "$required" ]]; then
            echo "error: missing required file: $required" >&2
            exit 1
        fi
    done
    if [[ -f "$XRT_SETUP" ]]; then
        # shellcheck disable=SC1090
        source "$XRT_SETUP" >/dev/null
    else
        echo "warning: XRT setup script not found at $XRT_SETUP; continuing" >&2
    fi
    mkdir -p -- "$(dirname -- "$OUT_PREFIX")"
    # Replacing a large existing result in place makes ext4 flush the whole new
    # file to disk before the run can finish (measured: 23 s becomes 60-80 s),
    # so remove the old result first.
    rm -f -- "${OUT_PREFIX}.csv"

    echo "engine:  full-fpga"
    echo "genome:  $GENOME"
    echo "guides:  $GUIDES"
    echo "output:  ${OUT_PREFIX}.csv"
    echo "xclbin:  $FULL_FPGA_XCLBIN"
    echo

    flags=()
    [[ "$BEST_IN_WINDOW" == true ]] && flags+=(--best-in-window)
    [[ "$ALLOW_PAM_EDITS" == true ]] && flags+=(--allow-pam-edits)
    exec "$FULL_FPGA_HOST" \
        --xclbin "$FULL_FPGA_XCLBIN" \
        --genome "$GENOME" \
        --guides "$GUIDES" \
        --out "$OUT_PREFIX" \
        --max-edits "$MAX_EDITS" \
        --max-mismatches "$MAX_MISMATCHES" \
        --max-mismatches-bulge "$MAX_MISMATCHES_BULGE" \
        --max-bulges "$MAX_BULGES" \
        --threads "$THREADS" \
        --window "$WINDOW_SIZE" \
        "${flags[@]}"
elif [[ "$ENGINE" != relev ]]; then
    echo "error: ENGINE must be relev or full-fpga, not '$ENGINE'" >&2
    exit 1
fi

for required in "$GENOME" "$GUIDES" "$XCLBIN" "$NATIVE_LIB"; do
    if [[ ! -f "$required" ]]; then
        echo "error: missing required file: $required" >&2
        exit 1
    fi
done

if [[ ! -d "$ROOT/bin" ]]; then
    echo "error: $ROOT/bin not found; build first with:" >&2
    echo "  mkdir -p bin && javac -d bin PostAutoFFinder/*.java" >&2
    exit 1
fi

# This FPGA image exposes exactly 128 guide lanes and FpgaCandidateSource
# rejects any other guide count, so fail here with a clearer message.
guide_count="$(grep -c '' -- "$GUIDES")"
if [[ "$guide_count" -ne 128 ]]; then
    echo "error: fpga mode requires exactly 128 guides, but $GUIDES has $guide_count" >&2
    echo "       pad the guide file, or use a different candidate source" >&2
    exit 1
fi

# XRT provides the runtime the JNI library links against.
if [[ -f "$XRT_SETUP" ]]; then
    # shellcheck disable=SC1090
    source "$XRT_SETUP" >/dev/null
else
    echo "warning: XRT setup script not found at $XRT_SETUP; continuing" >&2
fi

mkdir -p -- "$(dirname -- "$OUT_PREFIX")"

echo "engine:  relev"
echo "genome:  $GENOME"
echo "guides:  $GUIDES ($guide_count guides)"
echo "output:  ${OUT_PREFIX}.csv"
echo "xclbin:  $XCLBIN"
echo

exec java \
    "-Xmx${JAVA_HEAP}" \
    "-XX:MaxDirectMemorySize=${JAVA_DIRECT_MEM}" \
    -Dautoffinder.candidateSource=fpga \
    "-Drelev.xclbin=$XCLBIN" \
    "-Drelev.nativeLibrary=$NATIVE_LIB" \
    -cp "$ROOT/bin" PostAutoFFinder.AutoOffTargetSearchAlign \
    "$GENOME" \
    "$GUIDES" \
    "$OUT_PREFIX" \
    "$MAX_EDITS" \
    "$MAX_MISMATCHES" \
    "$MAX_MISMATCHES_BULGE" \
    "$MAX_BULGES" \
    "$THREADS" \
    "$BEST_IN_WINDOW" \
    "$WINDOW_SIZE" \
    "$PAM" \
    "$ALLOW_PAM_EDITS" \
    unused

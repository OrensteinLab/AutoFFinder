#!/usr/bin/env bash
#
# Run PostAutoFFinder over the human genome using the live ReLev FPGA adapter
# for stage-1 candidate generation.
#
# In fpga mode no candidate files are read: ReLev runs on the FPGA per
# chromosome and PostAutoFFinder decodes its raw records directly. Argument 13
# is therefore unused and passed as "unused".
#
# Override any of the variables below from the environment, e.g.
#   MAX_EDITS=4 THREADS=16 ./experiment.sh
set -euo pipefail

ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

GENOME="${GENOME:-$ROOT/genome/hg38_only_chrs.fa}"
GUIDES="${GUIDES:-$ROOT/sgRNAs.txt}"
OUT_PREFIX="${OUT_PREFIX:-$ROOT/results/run}"

# The in-tree image, ReLev/fpga/automata.hw.xclbin, currently hangs inside the
# kernel and never returns a candidate: the static-variable resets in
# fpga/krnl_automata.cpp stall the dataflow region. Until that is rebuilt, this
# defaults to the last image known to complete. Override XCLBIN once the
# in-tree image is fixed.
XCLBIN="${XCLBIN:-/home/tjt7a/src/old/relev/automata.hw.xclbin}"
NATIVE_LIB="${NATIVE_LIB:-$ROOT/ReLev/fpga/librelev_jni.so}"
XRT_SETUP="${XRT_SETUP:-/opt/xilinx/xrt/setup.sh}"
KNOWN_HANGING_XCLBIN="$ROOT/ReLev/fpga/automata.hw.xclbin"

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

if [[ "$(readlink -f -- "$XCLBIN")" == "$(readlink -f -- "$KNOWN_HANGING_XCLBIN")" ]]; then
    echo "warning: $XCLBIN is the image that hangs inside the kernel." >&2
    echo "         Expect no candidates and no completion until it is rebuilt." >&2
fi

# XRT provides the runtime the JNI library links against.
if [[ -f "$XRT_SETUP" ]]; then
    # shellcheck disable=SC1090
    source "$XRT_SETUP" >/dev/null
else
    echo "warning: XRT setup script not found at $XRT_SETUP; continuing" >&2
fi

mkdir -p -- "$(dirname -- "$OUT_PREFIX")"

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

# AutoFFinder

AutoFFinder is a runtime-reconfigurable hardware-software pipeline for
multi-guide CRISPR/Cas9 off-target search. It runs in two stages:

| Stage | What it does | Where it runs |
| --- | --- | --- |
| **1. Candidate generation** | Scans the genome and reports *candidate end positions* — a guide ID and a position where an off-target alignment might end. No alignment, no mismatch/bulge breakdown. | **ReLev** on an FPGA, or **Stomata** on an NVIDIA GPU |
| **2. Validation** | Reconstructs the exact alignment at each candidate and enforces separate mismatch, bulge, PAM, and total-edit limits. | **PostAutoFFinder**, Java on the CPU |

Stage 1 is deliberately permissive: it applies a single global
Levenshtein-distance threshold and over-reports. Stage 2 does the precise work.
The two stages live in this repository but are built and run separately.

---

## Quick start

### No hardware: run the toy example

Verifies your Java build end to end in a few seconds, using a small synthetic
genome with known planted off-target sites.

```bash
mkdir -p bin && javac -d bin PostAutoFFinder/*.java

java -cp bin PostAutoFFinder.AutoOffTargetSearchAlign \
  examples/toy/toy.fa examples/toy/guides.txt examples/toy/out \
  6 6 4 2 4 false 50 NGG false examples/toy/candidates
```

See [`examples/toy/README.md`](examples/toy/README.md) for the planted sites and
the expected output.

### With an FPGA: run the real genome

```bash
./experiment.sh
```

[`experiment.sh`](experiment.sh) runs the full hg38 search with the 128 guides
in `sgRNAs.txt` using the live ReLev FPGA adapter. Read
[Running on the FPGA](#running-on-the-fpga) first — it has prerequisites.

---

## Repository layout

- `PostAutoFFinder/`: Java CPU post-processing implementation (stage 2).
- `ReLev/`: FPGA overlay and host code for candidate generation (stage 1).
  This directory is a Git submodule.
- `Stomata/`: Stomata v0.11.0 source with the modifications used to generate
  AutoFFinder-compatible stage-1 candidates, benchmark guide sets, and the
  stage-1 benchmark runner.
- `examples/toy/`: small synthetic genome, guides, and candidate files for
  testing without hardware or a reference genome.
- `experiment.sh`: full-genome FPGA run with the repository's default parameters.
- `sgRNAs.txt`: example guide file, 128 guides.
- `genome/`: reference FASTA and its per-chromosome splits (not tracked).

## Requirements

| For | You need |
| --- | --- |
| PostAutoFFinder (always) | Java 17 or later. No external Java libraries. |
| ReLev FPGA stage 1 | An AMD Alveo U280, XRT, Vitis, and the prerequisites in [`ReLev/README.md`](ReLev/README.md) |
| Stomata GPU stage 1 | CUDA 11.8+, CMake 3.20+, a C++17 compiler; see [`Stomata/README.md`](Stomata/README.md) |

## Clone

```bash
git clone --recurse-submodules https://github.com/OrensteinLab/AutoFFinder.git
cd AutoFFinder
```

If the repository was cloned without submodules:

```bash
git submodule update --init --recursive
```

## Build PostAutoFFinder

From the repository root:

```bash
mkdir -p bin
javac -d bin PostAutoFFinder/*.java
```

---

## Running on the FPGA

This is the primary pipeline: ReLev generates candidates live on the FPGA and
hands its raw records straight to Java, so **no intermediate candidate files are
created or read**.

> **Image compatibility: `ReLev/fpga/automata.hw.xclbin` hangs.** On a U280
> with XRT 2.16.204, that image blocks indefinitely inside the kernel and never
> returns a candidate. This is not a JNI fault: ReLev's own `fpga/host.exe`,
> with the same image and a correct edit-distance byte, also hangs at
> `Running Kernel` (killed after 105 s on chr21, zero matches), while an image
> built from an earlier automaton revision processes the same input in 284 ms.
>
> The automaton itself is not the problem — `fpga/automata_single_file.cpp` is
> byte-identical to the last known-good revision. The only functional
> difference is in `fpga/krnl_automata.cpp`, which adds five static-variable
> resets (`packetcounter`, `ragg_id`, `pattern_id`, `counter`) intended to make
> the kernel safe for repeated invocation. Those resets stall the dataflow
> region. Until that image is rebuilt without them, use an image built from the
> earlier `krnl_automata.cpp` (this is what `experiment.sh` defaults to); see
> [Running repeatedly on one device](#running-repeatedly-on-one-device) for why
> the resets were added and how the host side compensates instead.

### 1. Check the device is present

```bash
source /opt/xilinx/xrt/setup.sh
xbutil examine
```

Look for your U280 under `Devices present` with `Device Ready: Yes`. The JNI
code opens XRT device index `0`; if the U280 is not device 0, change the index
in `ReLev/fpga/host/relev_jni.cpp` and rebuild.

### 2. Build the FPGA image and JNI library

A prebuilt `.xclbin` is intentionally not distributed, because FPGA images are
platform-specific. After loading the Vitis and XRT environments:

```bash
export JAVA_HOME=/path/to/jdk
make -C ReLev/fpga automata
make -C ReLev/fpga xclbin
make -C ReLev/fpga jni
```

This produces `ReLev/fpga/automata.hw.xclbin` and
`ReLev/fpga/librelev_jni.so`. **Both are required** — building only the JNI
library is insufficient, because the `.xclbin` contains the repeated-invocation
reset. Validate a newly generated `.xclbin` once on your U280 before relying on
a full-genome result.

If your installed U280 platform lives at a different path than the Makefile
assumes, pass it explicitly:

```bash
make -C ReLev/fpga \
  DEVICE=/opt/xilinx/platforms/<installed-u280-platform>/<platform>.xpfm \
  automata xclbin
```

### 3. Check your guide file

The FPGA image exposes exactly **128 guide lanes**, and the adapter rejects any
other guide count. The included `sgRNAs.txt` has exactly 128 guides.

```bash
grep -c '' sgRNAs.txt   # must print 128
```

### 4. Run

The simplest route is the provided script:

```bash
./experiment.sh
```

It resolves absolute paths, sources XRT, checks the prerequisites above, and
runs with the repository's default parameters. Override any of them from the
environment:

```bash
MAX_EDITS=4 THREADS=16 OUT_PREFIX=results/ed4 ./experiment.sh
```

The equivalent explicit command:

```bash
source /opt/xilinx/xrt/setup.sh

java -Xmx32g -XX:MaxDirectMemorySize=8g \
  -Dautoffinder.candidateSource=fpga \
  -Drelev.xclbin=$PWD/ReLev/fpga/automata.hw.xclbin \
  -Drelev.nativeLibrary=$PWD/ReLev/fpga/librelev_jni.so \
  -cp bin PostAutoFFinder.AutoOffTargetSearchAlign \
  genome/hg38_only_chrs.fa sgRNAs.txt results/run \
  6 6 4 2 32 false 50 NGG false unused
```

Notes on this command:

- Both `relev.xclbin` and `relev.nativeLibrary` should be **absolute** paths.
  Omit `relev.nativeLibrary` only when `librelev_jni` is already discoverable
  through `java.library.path`.
- The final argument (`unused`) is the candidate-source path. The fpga source
  ignores it, but the argument is still positionally required.
- `-XX:MaxDirectMemorySize` matters: the adapter allocates a *direct*
  ByteBuffer roughly the size of each chromosome (~250 MB for chr1), and direct
  memory is capped separately from the heap.

### Running repeatedly on one device

ReLev's detection-position counter is **not reset between kernel
invocations**. Each call adds the padded length of its input to the counter,
which is device-global, 32 bits wide, and survives `load_xclbin` because XRT
skips reprogramming when the image is already loaded. A call's positions
therefore carry an arbitrary base: the total input submitted to the device
before it, modulo 2^32. A single-shot host on a freshly programmed device
never notices; this adapter invokes the kernel once per chromosome *and*
strand, so it must correct for it.

`relev_jni.cpp` measures the base on every call instead of assuming it. The
kernel scans the 4096-byte pattern block like any other input, so each guide
matches its own text there, at a known offset. With base `B`, guide `g`'s exact
self-match is reported at `B - 4096 + g * 32 + 23`, and sequence position `j`
at `B + j`. `B` is the value for which all 128 self-matches are present; the
adapter then rebases every position, drops the pattern-block matches and the
matches in the trailing alignment padding (neither has a genomic coordinate),
and fails with an error if the self-matches are missing or any position falls
outside the call's input.

The adapter also zeroes the output buffer before each run. The kernel writes
only as many records as it finds, so a call producing fewer records than its
predecessor would otherwise leave stale records ahead of the old terminator.

Verified on a full hg38 run (25 records, both strands, 128 guides, edit
distance 6, one process, 843 s of stage-2-inclusive wall time): 48,430,569
alignments. The chr1 forward rows are identical to a `file`-mode run on a
capture from a different image and the standalone host (2,068,289 rows), and
the chr21 rows are identical to a standalone chr21 run (603,678 rows).

### FPGA constraints

- **Platform:** The Makefile and connectivity configuration target an Alveo
  U280 using HBM. An `.xclbin` built here cannot run on another card.
  Supporting another card requires changing `DEVICE`, adapting
  `ReLev/fpga/HBM_connectivity.cfg` for that card's memory resources, and
  rebuilding the kernel and bitstream.
- **Guide count:** exactly 128 non-empty guide lines.
- **Edit distance:** thresholds 0 through 6 only.
- **PAM is fixed in hardware.** ReLev reads the first 20 symbols of every guide
  and stores a `TGG` suffix in the pattern buffer. Independently of that stored
  suffix, the FPGA automaton hard-codes the SpCas9 PAM as `[ACGT]GG`. A
  reference-genome `N` does **not** satisfy this wildcard and is not accepted by
  the automaton's mismatch predicates. Another PAM requires changing the ReLev
  host/kernel configuration and rebuilding.
- **Execution model:** AutoFFinder creates forward and reverse-complement
  chromosome files and invokes the FPGA once per chromosome and strand.

### Known gaps

- The FPGA output buffer is sized from the chromosome input. The kernel does
  not expose an explicit output-capacity guard, so an unusually dense match set
  can exceed the allocated output buffer.
- ReLev also scans the pattern block and the zero padding used to align each
  input to a 64-byte transfer, and reports matches in both. The JNI adapter
  removes them; the standalone `fpga/host.exe` does not, so text captures made
  with it contain a few hundred such records per chromosome.

See [`ReLev/README.md`](ReLev/README.md) for ReLev-specific build details.

---

## Command reference

```bash
java -cp bin PostAutoFFinder.AutoOffTargetSearchAlign \
  <genome-fasta> \
  <guide-file-or-sequence> \
  <output-prefix> \
  <maxE> <maxM> <maxMB> <maxB> \
  <threads> \
  <best-in-window> <best-window-size> \
  <PAM> <allow-PAM-edits> \
  <candidate-source-path>
```

| # | Argument | Meaning |
| ---: | --- | --- |
| 1 | `genome-fasta` | Reference genome in FASTA format. |
| 2 | `guide-file-or-sequence` | Guide file, or one guide sequence supplied directly. |
| 3 | `output-prefix` | Output path **without** the `.csv` suffix. |
| 4 | `maxE` | Maximum total edits. |
| 5 | `maxM` | Maximum mismatches for an alignment *without* bulges. |
| 6 | `maxMB` | Maximum mismatches for an alignment *containing* bulges. |
| 7 | `maxB` | Maximum number of bulges. |
| 8 | `threads` | Number of CPU post-processing threads. |
| 9 | `best-in-window` | `true` to retain only the best alignment per locus window. |
| 10 | `best-window-size` | Locus-window size, used when `best-in-window` is true. |
| 11 | `PAM` | PAM suffix, for example `NGG`. |
| 12 | `allow-PAM-edits` | `true` to allow edits inside the PAM. |
| 13 | `candidate-source-path` | Interpreted according to the selected candidate source. |

Boolean arguments are case-sensitive: write `true` or `false`.

## Inputs

### Reference FASTA

Multi-FASTA input is supported. On the first run, PostAutoFFinder creates, next
to the FASTA:

- `<genome-name>_split/`: one forward sequence file per FASTA record;
- `<genome-name>_split_rc/`: the corresponding reverse-complement files.

Existing split directories are **reused** on later runs and are not
regenerated, so delete them if you change the FASTA. FASTA headers determine
the chromosome filenames, so candidate filenames must use the same names.

### Guide file

One guide per line, including its PAM suffix:

```text
GAGTCCGAGCAGAAGAAGAANGG
```

Guide IDs in candidate files are zero-based line indexes. DNA bases and `N` are
supported.

## Other candidate sources

Select the source with the Java system property
`autoffinder.candidateSource`. The default is `file`.

| Value | Stage 1 | Reads |
| --- | --- | --- |
| `file` (default) | Stomata GPU, or any compatible generator | Text candidate files |
| `binary` | ReLev, captured to disk | Raw 8-byte ReLev records |
| `fpga` | ReLev, live | Nothing — see [above](#running-on-the-fpga) |

### Text candidate files (`file`)

```bash
java -cp bin PostAutoFFinder.AutoOffTargetSearchAlign \
  genome.fa sgRNAs.txt results/run \
  6 6 4 2 32 false 50 NGG false candidates
```

For a split chromosome file named `chr1.txt`, the candidate directory must
contain:

```text
candidates/chr1_fw.txt
candidates/chr1_rc.txt
```

Each line is `<end-position>:<guide-id>`, for example:

```text
1048576:3
```

Positions are relative to the corresponding forward or reverse-complement split
sequence, **not** genomic coordinates. Missing chromosome/strand files are
skipped silently. Lines that do not match the format are ignored, and
consecutive duplicate positions for the same guide are dropped.

### Stomata GPU candidate generation

The vendored Stomata source includes the changes used for the GPU stage-1
experiments:

- batch-mode propagation of `--no-deduplicate`;
- explicit failure instead of silent truncation when a Myers/Levenshtein GPU
  hit buffer fills;
- direct per-chromosome `endPosition:guideID` output for PostAutoFFinder; and
- removal of synthetic trailing separator bases from candidate output.

Build it from the repository root:

```bash
cmake -S Stomata -B Stomata/build \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CUDA_ARCHITECTURES=<gpu-architecture>
cmake --build Stomata/build -j"$(nproc)"
```

For one batch search, create separate Stomata indexes for the forward and
reverse-complement chromosome FASTAs, then run the binary once per index:

```bash
Stomata/build/src/stomata \
  --genome forward.fa.st \
  --spacer-file guides.tsv \
  --threshold 6 \
  --distance-mode levenshtein \
  --strand plus \
  --no-deduplicate \
  --no-compute-mismatches \
  --no-scores \
  --no-treat-u-as-t \
  --autoofftarget-output-dir candidates \
  --autoofftarget-trim-trailing 7
```

The full benchmark runner is
[`Stomata/run_stomata_stage1.sh`](Stomata/run_stomata_stage1.sh). It prepares
the forward and reverse-complement indexes, runs the edit-distance and
guide-count experiments, records timing and memory measurements, and writes
candidate directories consumable by PostAutoFFinder. The exact guide subsets
are in [`Stomata/benchmark_guides/`](Stomata/benchmark_guides/).

Configure its input chromosome directories through environment variables:

```bash
HG38_FORWARD_DIR=/data/hg38_split \
HG38_REVERSE_DIR=/data/hg38_split_rc \
STOMATA_OUTPUT_PARENT=/data/results \
Stomata/run_stomata_stage1.sh hg38
```

For CHM13, use `CHM13_FORWARD_DIR` and `CHM13_REVERSE_DIR`. Pass `all` to run
both assemblies. See [`Stomata/LOCAL_CHANGES.md`](Stomata/LOCAL_CHANGES.md)
for the implementation rationale and upstream provenance.

### Raw ReLev binary captures (`binary`)

Binary mode decodes the raw 8-byte records emitted by ReLev without converting
them to intermediate text files:

```bash
java \
  -Dautoffinder.candidateSource=binary \
  -Drelev.binary.forwardDir=/data/relev/forward \
  -Drelev.binary.reverseDir=/data/relev/reverse \
  -Drelev.binary.editDistance=6 \
  -cp bin PostAutoFFinder.AutoOffTargetSearchAlign \
  genome.fa sgRNAs.txt results/run \
  6 6 4 2 32 false 50 NGG false /data/relev
```

The forward and reverse directories must contain files named
`<split-sequence-filename>_ed<distance>.out`. For example, `chr1.txt_ed6.out`
corresponds to `chr1.txt`.

If the directory properties are omitted, binary mode interprets argument 13 as
a root directory and defaults to `<root>/hg38_only_chrs_split/` and
`<root>/hg38_only_chrs_split_rc/`. The explicit directory properties are
recommended for other genomes or naming schemes.

Each raw record is little-endian:

| Bytes | Field |
| ---: | --- |
| 4 | signed candidate end position |
| 2 | unsigned 16-bit match mask |
| 1 | unsigned automata group ID |
| 1 | valid flag |

Each group contains 16 guide lanes. A record with `valid = 0` terminates the
stream. The decoder rejects malformed records, missing terminators, guide IDs
outside the supplied guide count, and decreasing positions for the same guide.
Exact duplicate positions for a guide are removed.

Binary captures support 1–128 guides. Their active guide lanes must correspond
to the first lines of the supplied guide file.

Unlike text mode, which skips missing chromosome/strand files, **binary mode
treats a missing, truncated, or unterminated capture as a fatal error** and
exits non-zero. Every chromosome in the FASTA must therefore have a capture in
both the forward and reverse directories; use a single terminator record
(8 zero bytes) for a strand with no candidates.

Text and binary mode are verified to agree: decoding one chr1 forward capture
of 8,235,087 candidates through both paths produces identical CSV output.

In binary mode, PostAutoFFinder prints separate timings for mapping and loading
the raw buffers, Java binary decoding, candidate alignment post-processing, and
decoding plus post-processing.

---

## Output

PostAutoFFinder writes one combined `<output-prefix>.csv` with these columns:

| Column | Meaning |
| --- | --- |
| `Chromosome` | Chromosome name, from the FASTA header |
| `Strand` | `+` or `-` |
| `EndPosition` | Alignment end position |
| `Target` | The guide, as supplied |
| `SiteSeqPlusMaxEditsBefore` | Genomic window examined, including `maxE` extra bases before the site |
| `#Edit` | Total edits |
| `AlignedTarget` | Guide with alignment gaps |
| `AlignedText` | Genomic sequence with alignment gaps |
| `#Mismatches` | Mismatch count |
| `#Bulges` | Bulge count |

## Troubleshooting

| Message | Cause |
| --- | --- |
| `FPGA mode requires -Drelev.xclbin=<path-to-xclbin>` | The `relev.xclbin` property is unset or empty. |
| `This FPGA image requires exactly 128 targets, but received N` | Guide file does not have exactly 128 lines. |
| `FPGA edit distance must be between 0 and 6` | `maxE` is outside the range the FPGA supports. |
| `Native FPGA runner returned invalid byte count` | The kernel returned a size outside the allocated buffer — often the dense-match-set gap noted above. |
| `Chromosome is too large for one FPGA buffer` | A single record exceeds a 2 GB buffer. |
| `UnsatisfiedLinkError` on startup | `librelev_jni.so` was not found, or XRT was not sourced. |
| `Unknown candidate source 'X'; expected file, binary, or fpga` | Typo in `autoffinder.candidateSource`. |
| `Raw FPGA output does not exist: <path>` | Binary mode: no capture for that chromosome/strand. Binary mode does not skip missing files. |
| `Invalid raw FPGA output size N` | Binary mode: capture size is not a multiple of 8 bytes, so a record is truncated. |
| `FPGA output does not contain a termination record` | Binary mode: capture lacks its trailing `valid = 0` record. |
| `FPGA positions decreased for target N` | Binary mode: capture is not ordered by position within a guide lane. |
| `Guide file does not exist and the argument is not a DNA sequence` | Argument 2 is neither a readable file nor a bare `ACGTN` string. |
| `<genome> split is alredy exists, exits without splitting.` | Informational, not an error: existing split directories are being reused. |

## Tests

Self-contained raw-decoder checks:

```bash
java -cp bin PostAutoFFinder.RelevBinaryDecoderTest
```

These cover interleaved automata groups, duplicate removal, equivalence to the
text parser, decreasing-position rejection, and missing-terminator rejection.

Inspect one real binary capture:

```bash
java -cp bin PostAutoFFinder.RawBinaryCandidateSourceTest \
  <raw-root> <chromosome-file-name> <+|-> <edit-distance>
```

`RawBinaryCandidateSourceTest` expects the default hg38 subdirectory names
described above and decodes 128 guide lanes.

Summarize all captures for one edit distance:

```bash
java -cp bin PostAutoFFinder.RawBinaryBatchBenchmark <raw-root> <edit-distance>
```

## Notes

- PostAutoFFinder processes chromosome and strand files sequentially while
  parallelizing candidate validation within each file.
- Best-in-window mode processes one chromosome/strand candidate stream in one
  worker, so that a locus window cannot be split across independent workers.
- The text and raw-binary modes are fully implemented in Java. The live-FPGA
  adapter additionally requires its native JNI implementation to return
  ReLev's raw record format.

## How the pipeline works

ReLev reports candidate locations that satisfy a global Levenshtein-distance
threshold. A candidate identifies a guide and the end position of a possible
off-target alignment; it does not contain the reconstructed alignment or
separate mismatch and bulge counts.

PostAutoFFinder extracts a short genomic window ending at each candidate
position and performs semiglobal alignment reconstruction. It applies:

- a maximum total-edit threshold;
- a mismatch threshold for alignments without bulges;
- a mismatch threshold for alignments with bulges;
- a maximum bulge count;
- PAM matching, optionally allowing edits within the PAM; and
- optional best-alignment selection within a genomic window.

The general reconstruction algorithm builds a dynamic-programming matrix and
uses a memoized constrained traceback. Traceback states include the target and
text coordinates and the mismatch and bulge counts, avoiding repeated
evaluation of the same subproblem. Thread-local primitive workspaces reduce
allocation and garbage-collection overhead.

For configurations allowing at most one bulge, a fast path first evaluates
mismatch-only and single-bulge cases in linear time. It falls back to the
memoized algorithm whenever the shortcut cannot preserve the general
algorithm's result. This validated fast path is always used when applicable.

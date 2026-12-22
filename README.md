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

> **Image compatibility.** The kernel must be built from the current
> `ReLev/fpga/krnl_automata.cpp`. Two earlier generations of image exist and
> neither is safe:
>
> | Image built from | Behaviour |
> | --- | --- |
> | Kernel without per-invocation resets | Runs, but only reads the guides and edit distance on the **first call after the device is programmed**. Later calls silently reuse that first configuration and report positions with a running offset. Correct only if every call uses the same guides and edit distance. |
> | Kernel with resets written as `packetcounter < NUM_AUTOMATA` | **Hangs** on any real input and never returns a candidate. |
>
> The hang is a Vitis HLS 2023.2 miscompile, not a design fault: once the
> packet counter is reset per call, HLS turns the test `packetcounter < 128`
> into `packetcounter == 128`. Packet 128 (the first data packet) is handled
> correctly, every later packet is marked as configuration for a group that
> does not exist, and the end-of-input marker is swallowed. The current source
> tracks the configuration window with an explicit flag, which HLS compiles
> correctly. See [Validate a new image](#validate-a-new-image) for a
> two-minute check that tells the three behaviours apart.
>
> Images from those generations also took about two days to build. The current
> automaton source keeps each automaton's state in two bit-vectors instead of
> 328 separate members, which cuts the HLS compile from about 50 hours to under
> 4 minutes without changing the matching logic.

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
platform-specific. You need Vitis 2023.2 (the version the kernel was verified
with), XRT, and the U280 platform package
`xilinx_u280_gen3x16_xdma_1_202211_1` under `/opt/xilinx/platforms`.

```bash
source /tools/Xilinx/Vitis/2023.2/settings64.sh
source /opt/xilinx/xrt/setup.sh
export JAVA_HOME=/path/to/jdk

make -C ReLev/fpga automata   # HLS compile  -> automata.hw.xo      (about 4 minutes)
make -C ReLev/fpga xclbin     # link/P&R     -> automata.hw.xclbin  (about 3 hours)
make -C ReLev/fpga jni        # JNI adapter  -> librelev_jni.so     (seconds)
make -C ReLev/fpga host       # standalone host.exe, used for validation
```

The link step is long, so run the image build detached so that it survives
your terminal:

```bash
cd ReLev/fpga
nohup make automata xclbin > build.log 2>&1 &
```

Progress is in `build.log` and under `all_logs/hw/`. The link step reports six
numbered tasks; on a 32-core machine they took 43 min (linking the kernel to
the platform), 7 min (logic optimization), 71 min (placement), 33 min (routing)
and 19 min (bitstream). The build is finished when `build.log` ends with
`Total elapsed time` for the link step and `automata.hw.xclbin` exists. It
should report that the kernel clock (`ulp_ucs_aclk_kernel_00`, listed first) achieved
the full 300 MHz:

```bash
grep 'Achieved Freq' ReLev/fpga/automata.hw.xclbin.info   # 300 MHz, then 500 MHz
```

To rebuild from scratch, run `make -C ReLev/fpga cleanall` first; otherwise
`make` rebuilds only what is older than the kernel sources.

After the compile step you can confirm the kernel was not hit by the
miscompile described above before spending three hours on the link:

```bash
grep -E "configuring|32'd128" ReLev/fpga/all_builds/hw/automata.hw/krnl_automata/krnl_automata/solution/syn/verilog/krnl_automata_mark_input_packets.v
```

A correct build has a `configuring` register and the only use of `32'd128` is
the line that clears it (`packetcounter... != 32'd128`). If instead a packet
counter compared with `== 32'd128` decides whether a packet is data, stop and
fix the source.

If your installed U280 platform lives at a different path than the Makefile
assumes, pass it explicitly:

```bash
make -C ReLev/fpga \
  DEVICE=/opt/xilinx/platforms/<installed-u280-platform>/<platform>.xpfm \
  automata xclbin
```

#### Validate a new image

Check every newly built image on the card before trusting a genome run. Use a
small input (the mitochondrial chromosome is ideal; any run creates
`<genome>_split/chrM.txt`) and call the kernel three times without
reprogramming, changing the edit distance in the middle:

```bash
cd ReLev/fpga
for ed in 6 0 6; do
  timeout 120 ./host.exe automata.hw.xclbin ../../genome/hg38_only_chrs_split/chrM.txt ../../sgRNAs.txt $ed \
    | grep -c '^Match'
done
```

| Result | Meaning |
| --- | --- |
| Three counts printed within seconds; the first and third are equal and the second is much smaller | Correct: the image reconfigures on every call. |
| Three equal counts | The image ignores reconfiguration after its first call (kernel without resets). |
| `timeout` kills the first run at `Running Kernel` | The image hangs (the miscompile above). |

A hung kernel stays hung until the device is reprogrammed, and XRT does not
reprogram when asked to load the image that is already loaded. Load any other
image once (for example by running `host.exe` with it) before testing again.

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

AutoFFinder invokes the kernel once per chromosome *and* strand, so one run is
about 50 kernel calls on the same programmed device. The current kernel resets
its state on every call: it reads the guides and edit distance from the
4096-byte pattern block at the start of the input and reports each match at its
1-based end position in the sequence.

Images built from the kernel without resets behave differently after their
first call, and `relev_jni.cpp` still supports them for positions. In those
images the position counter keeps running across calls (it is device-global,
32 bits wide, and survives `load_xclbin`, because XRT skips reprogramming when
the image is already loaded), and the pattern block is scanned as if it were
genome. The adapter uses that: each guide matches its own text in the pattern
block at a known offset, so with base `B`, guide `g`'s exact self-match is
reported at `B - 4096 + g * 32 + 23` and sequence position `j` at `B + j`. `B`
is the value for which all 128 self-matches are present. The adapter rebases
every position and drops the pattern-block matches and the matches in the
trailing alignment padding. When no self-matches are present the pattern block
was consumed as configuration, the base is 0, and positions are used as they
are. In both cases a position outside the call's input is an error.

The adapter cannot detect that such an image ignored a *changed edit distance*:
the records look valid. That is the reason to build and validate the current
kernel rather than rely on an older image.

The adapter opens the device, loads the image and parses the guide file on the
first call and reuses them afterwards; each is redone only if its file's path,
size or modification time changes. The chromosome is read directly into the
FPGA input buffer, so a call costs little more than the kernel itself (about
2 s for chr1, of which 1.5 s is the kernel). Set `RELEV_JNI_TIMING=1` to print
the time spent in each phase of every call to stderr.

The adapter also zeroes the output buffer before each run. The kernel writes
only as many records as it finds, so a call producing fewer records than its
predecessor would otherwise leave stale records ahead of the old terminator.

Verified on full hg38 runs (25 records, both strands, 128 guides, edit
distance 6, one process): 48,430,569 alignments in 111 s with an image built
from the current sources. An image of the older, non-resetting kind produces
exactly the same rows. The chr1 forward rows are
identical to a `file`-mode run on a capture from a different image and the
standalone host (2,068,289 rows), and the chr21 rows are identical to a
standalone chr21 run (603,678 rows). On chr21 the current image also matches
the older one record for record at edit distance 3, when the older one is
freshly programmed with that edit distance.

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
- ReLev also scans the zero padding used to align each input to a 64-byte
  transfer (and, in images without per-call resets, the pattern block) and
  reports matches there. The JNI adapter removes them; the standalone
  `fpga/host.exe` does not, so text captures made with it can contain such
  records.
- An input shorter than the 4096-byte pattern block never completes: the
  end-of-input marker arrives inside the configuration window and is not
  forwarded. The adapter always sends the full block, so this only affects
  hand-written hosts.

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

FPGA kernel, simulated (needs Vitis HLS, no card and no input files):

```bash
source /tools/Xilinx/Vitis_HLS/2023.2/settings64.sh
make -C ReLev/fpga csim    # C simulation
make -C ReLev/fpga cosim   # also synthesizes and simulates the generated RTL
```

This calls the kernel five times in one run with different guides and edit
distances and checks every call's records, ending with `RESULT PASS` or
`RESULT FAIL`. Run `cosim` after changing the kernel and before building an
image; see [`ReLev/README.md`](ReLev/README.md).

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

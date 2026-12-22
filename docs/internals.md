# How it works

Background for people changing AutoFFinder or debugging it. None of this is
needed to run it.

## The two stages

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

## Execution notes

- PostAutoFFinder processes chromosome and strand files sequentially while
  parallelizing candidate validation within each file.
- Best-in-window mode processes one chromosome/strand candidate stream in one
  worker, so that a locus window cannot be split across independent workers.
- The text and raw-binary modes are fully implemented in Java. The live-FPGA
  adapter additionally requires its native JNI implementation to return
  ReLev's raw record format.

## Calling the FPGA repeatedly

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
distance 6, one process): 48,430,569 alignments in about 85 s with an image built
from the current sources. An image of the older, non-resetting kind produces
exactly the same rows. The chr1 forward rows are
identical to a `file`-mode run on a capture from a different image and the
standalone host (2,068,289 rows), and the chr21 rows are identical to a
standalone chr21 run (603,678 rows). On chr21 the current image also matches
the older one record for record at edit distance 3, when the older one is
freshly programmed with that edit distance.

## Where the time goes

One full hg38 run (128 guides, edit distance 6, 32 threads, per-chromosome
files already split and in the file cache):

| Component | Time |
| --- | --- |
| **Stage 1: candidate generation** | **about 39 s** |
| FPGA kernel running (50 calls) | 22.5 s |
| Copying records out and rebasing positions | 5.1 s |
| Reading chromosome files into the FPGA input buffer | 3.5 s |
| Decoding records into Java candidates | 2.5 s |
| Zeroing the output buffer | 1.0 s |
| Transfers to and from the card | 1.2 s |
| Opening the device, image and guides | 0.3 s |
| Other (Java buffer allocation, call overhead) | 2.9 s |
| **Stage 2: alignment and writing the CSV** | **34.4 s** |
| **Reading each chromosome into Java for stage 2** | **5.9 s** |

The rows add up to about 79 s. Whole runs measured 83 to 87 s, on a machine
that was also running two other FPGA builds at the time.

The kernel takes one clock per genome symbol. It took 37.1 s when the automata
stage restarted a 32-iteration pipeline for every input packet, which Vitis HLS
schedules as 58 clocks per 32 symbols; with the sequence handled in one loop it
takes 22.5 s and returns the same records. Under the same load, the image with
the earlier stage ran 104 to 109 s against 89 to 91 s for the current one
(each including a few seconds to reprogram the card).

The FPGA returns 287.8 million candidates, which stage 2 reduces to 48.4
million alignments. Opening the device takes a few seconds longer when the
card has to be reprogrammed with a different image. The first run on a new
genome also splits the FASTA, which adds about a minute.

The stage 1 rows other than decoding and "other" come from
`RELEV_JNI_TIMING=1` on the current image. The Java rows were measured with
temporary timers around the calls in `processChromosome`, on the previous
image; the kernel change does not affect them.

## Engines compared

`experiment.sh` can run either engine (`ENGINE=relev`, the default, or
`ENGINE=full-fpga`). The second is the kernel and C++ host of the separate
AutoFFinder-FPGA project: ReLev's automata with PostAutoFFinder's alignment
behind them as pipeline logic. The one-clock-per-symbol automata stage ReLev
now uses came from that project.

Full hg38, 128 guides, default limits, 32 threads, result written to a new
file on the same disk, three runs each:

| | `relev` | `full-fpga` |
| --- | ---: | ---: |
| Wall time | 83 to 87 s | 23.6 to 24.4 s |
| Kernel time | 22.5 s | 21.3 s (includes input transfer) |
| Kernel clock | 286.3 MHz | 300 MHz |
| Candidates returned to the host | 287,844,801 | 0 |
| Rows | 48,430,569 | identical |
| Row order | varies between runs | sorted; the file is byte-identical between runs |

Checks made on the card before adopting it:

- The full-genome rows equal the `relev` rows (same sorted checksum) in every
  run.
- On hg38 chr21 and chrM as downloaded from UCSC (lowercase bases, wrapped
  lines), the rows equal the `relev` rows under ten settings: the defaults; 4
  and 0 edits; 1 and 0 bulges; 3 mismatches; PAM edits allowed; and
  best-in-window with windows of 50 and 10. The two engines were alternated,
  so each run reprogrammed the card.
- Its own tests pass against this repository's Java: 1.5 million generated
  alignments case by case, and twelve end-to-end comparisons both as software
  and on the card.

Limits that differ from `relev`: the default image validates at most 2 bulges
and refuses a larger request with an error (the Java accepts more); guides
must be 23 symbols of A, C, G, T or N.

Overwriting a large existing result file in place is slow on ext4, because the
whole new file is flushed before the run can end (23 s became 60 to 80 s
here). `experiment.sh` therefore removes the old result first in this mode.

## Known gaps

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

See [`ReLev/README.md`](../ReLev/README.md) for ReLev-specific build details.

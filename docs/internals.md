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
distance 6, one process): 48,430,569 alignments in 111 s with an image built
from the current sources. An image of the older, non-resetting kind produces
exactly the same rows. The chr1 forward rows are
identical to a `file`-mode run on a capture from a different image and the
standalone host (2,068,289 rows), and the chr21 rows are identical to a
standalone chr21 run (603,678 rows). On chr21 the current image also matches
the older one record for record at edit distance 3, when the older one is
freshly programmed with that edit distance.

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

# Candidate sources

Stage 2 (PostAutoFFinder) can take its candidates from three places.

Select the source with the Java system property
`autoffinder.candidateSource`. The default is `file`.

| Value | Stage 1 | Reads |
| --- | --- | --- |
| `file` (default) | Stomata GPU, or any compatible generator | Text candidate files |
| `binary` | ReLev, captured to disk | Raw 8-byte ReLev records |
| `fpga` | ReLev, live | Nothing; see the [README](../README.md#run-on-the-fpga) |

## Text candidate files (`file`)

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

## Stomata GPU candidate generation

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
[`Stomata/run_stomata_stage1.sh`](../Stomata/run_stomata_stage1.sh). It prepares
the forward and reverse-complement indexes, runs the edit-distance and
guide-count experiments, records timing and memory measurements, and writes
candidate directories consumable by PostAutoFFinder. The exact guide subsets
are in [`Stomata/benchmark_guides/`](../Stomata/benchmark_guides/).

Configure its input chromosome directories through environment variables:

```bash
HG38_FORWARD_DIR=/data/hg38_split \
HG38_REVERSE_DIR=/data/hg38_split_rc \
STOMATA_OUTPUT_PARENT=/data/results \
Stomata/run_stomata_stage1.sh hg38
```

For CHM13, use `CHM13_FORWARD_DIR` and `CHM13_REVERSE_DIR`. Pass `all` to run
both assemblies. See [`Stomata/LOCAL_CHANGES.md`](../Stomata/LOCAL_CHANGES.md)
for the implementation rationale and upstream provenance.

## Raw ReLev binary captures (`binary`)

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

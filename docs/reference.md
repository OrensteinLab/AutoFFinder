# Reference

## Command line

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

## Live FPGA run, written out

`./experiment.sh` runs this command with paths resolved and prerequisites
checked.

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

## Error messages

| Message | Cause |
| --- | --- |
| `FPGA mode requires -Drelev.xclbin=<path-to-xclbin>` | The `relev.xclbin` property is unset or empty. |
| `This FPGA image requires exactly 128 targets, but received N` | Guide file does not have exactly 128 lines. |
| `FPGA edit distance must be between 0 and 6` | `maxE` is outside the range the FPGA supports. |
| `Native FPGA runner returned invalid byte count` | The kernel returned a size outside the allocated buffer — often the dense-match-set gap listed under [Known gaps](internals.md#known-gaps). |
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
described in [Candidate sources](candidate-sources.md#raw-relev-binary-captures-binary) and decodes 128 guide lanes.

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
image; see [`ReLev/README.md`](../ReLev/README.md).

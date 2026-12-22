# AutoFFinder

AutoFFinder finds CRISPR/Cas9 off-target sites for many guides at once. It
works in two stages:

| Stage | What it does | Where it runs |
| --- | --- | --- |
| **1. Candidate generation** | Scans the genome and reports positions where an off-target alignment *might* end. Fast and deliberately permissive. | **ReLev** on an FPGA (or **Stomata** on a GPU) |
| **2. Validation** | Reconstructs the alignment at each candidate and applies the mismatch, bulge, PAM and total-edit limits. | **PostAutoFFinder**, Java on the CPU |

The result is one CSV of validated off-target sites.

## Get the code and build

You need Java 17 or later.

```bash
git clone --recurse-submodules https://github.com/OrensteinLab/AutoFFinder.git
cd AutoFFinder
mkdir -p bin && javac -d bin PostAutoFFinder/*.java
```

If you cloned without `--recurse-submodules`, run
`git submodule update --init --recursive`.

## Try it without hardware

This runs stage 2 on a small synthetic genome with known off-target sites and
takes a few seconds:

```bash
java -cp bin PostAutoFFinder.AutoOffTargetSearchAlign \
  examples/toy/toy.fa examples/toy/guides.txt examples/toy/out \
  6 6 4 2 4 false 50 NGG false examples/toy/candidates
```

It writes `examples/toy/out.csv`. See
[`examples/toy/README.md`](examples/toy/README.md) for the expected rows.

## Run on the FPGA

This is the main pipeline: ReLev generates candidates on the FPGA and hands
them straight to Java, with no intermediate files.

**You need**

- An AMD Alveo U280 with XRT installed.
- Vitis 2023.2, to build the FPGA image.
- A reference genome in FASTA format, at `genome/hg38_only_chrs.fa` by default.
- A guide file with **exactly 128 guides**, one per line including the PAM
  (`sgRNAs.txt` is provided).

**1. Get the genome** (once; about 3 GB). This downloads the 25 hg38
chromosomes from UCSC into one FASTA file:

```bash
mkdir -p genome
for c in $(seq 1 22) X Y M; do
  curl -fsSL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr$c.fa.gz | gunzip -c
done > genome/hg38_only_chrs.fa
```

Any FASTA works; lowercase bases and wrapped lines are fine.

**2. Build the FPGA image and the native library** (once; the image takes
about 3 hours):

```bash
source /tools/Xilinx/Vitis/2023.2/settings64.sh
source /opt/xilinx/xrt/setup.sh
export JAVA_HOME=/path/to/jdk

make -C ReLev/fpga automata xclbin jni
```

[Building and validating the FPGA image](docs/fpga-image.md) covers running
the build detached, checking it, and validating the image on the card.

**3. Run**

```bash
./experiment.sh
```

The whole human genome with 128 guides takes about a minute and a half and
writes `results/run.csv` (about 6 GB). The first run also splits the genome
into per-chromosome files next to the FASTA, which adds about a minute.
[Where the time goes](docs/internals.md#where-the-time-goes) breaks the run
down.

To check your setup, the provided guides on the genome above give 48,430,569
alignments. Row order varies between runs, so compare sorted output:

```bash
LC_ALL=C sort results/run.csv | md5sum    # 753d668cd452149b5f32dffe672793bf
```

Settings are environment variables, for example:

```bash
GENOME=/data/genome.fa GUIDES=my_guides.txt MAX_EDITS=4 OUT_PREFIX=results/ed4 ./experiment.sh
```

The top of [`experiment.sh`](experiment.sh) lists them all.

### Faster: validate on the FPGA too

`ENGINE=full-fpga` uses the kernel from the separate AutoFFinder-FPGA
project, which generates the candidates and validates them on the card, so no
Java runs. It writes the same rows more than three times faster:

| Engine | Full hg38, 128 guides, 6 edits | Rows |
| --- | --- | --- |
| `relev` (default): ReLev on the FPGA, validation in Java | about 85 s | 48,430,569 |
| `full-fpga`: both stages on the FPGA | about 24 s | identical |

```bash
ENGINE=full-fpga ./experiment.sh
```

It expects a built checkout of AutoFFinder-FPGA next to this repository
(`../AutoFFinder-FPGA`, or set `AUTOFFINDER_FPGA`); build it by following its
README. Differences: the guide file may hold 1 to 128 guides, at most 2 bulges
are supported by the default image, no `_split` directories are needed, and
rows come out sorted. [Engines compared](docs/internals.md#engines-compared)
has the details and the checks behind the table.

## Output

`<output-prefix>.csv` has one row per validated off-target site:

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

## Limits of the FPGA path

- **Card:** Alveo U280 only. An image built here does not run on another card.
- **Guides:** exactly 128 per run.
- **Edit distance:** 0 to 6.
- **PAM:** fixed in hardware as `NGG`, and a genome `N` does not match it.
- **Image:** must be built from the current sources. Images from older kernel
  sources hang or silently ignore a changed guide set or edit distance; see
  [Image compatibility](docs/fpga-image.md#image-compatibility).

## Common problems

| Message | Cause |
| --- | --- |
| `error: fpga mode requires exactly 128 guides` | The guide file does not have exactly 128 lines. |
| `error: missing required file: ...` | The genome, guide file, FPGA image or native library is not where the script expects; set the matching variable. |
| `UnsatisfiedLinkError` on startup | `librelev_jni.so` was not built, or XRT was not sourced. |
| `FPGA edit distance must be between 0 and 6` | `MAX_EDITS` is outside the range the FPGA supports. |
| The run never finishes, or results look wrong after changing guides | The image was built from older sources; rebuild it and [validate it](docs/fpga-image.md#validate-a-new-image). |
| `<genome> split is alredy exists, exits without splitting.` | Not an error: existing per-chromosome files are being reused. Delete the `_split` directories if you change the FASTA. |

The full list is in the [reference](docs/reference.md#error-messages).

## More documentation

| Document | Contents |
| --- | --- |
| [Building and validating the FPGA image](docs/fpga-image.md) | Build steps and times, checks, on-card validation, image compatibility, constraints |
| [Candidate sources](docs/candidate-sources.md) | Using text candidate files, the Stomata GPU generator, or raw ReLev captures instead of the live FPGA |
| [Reference](docs/reference.md) | Every command-line argument, input formats, all error messages, tests |
| [How it works](docs/internals.md) | The alignment algorithm, how the FPGA is called repeatedly, known gaps |
| [`ReLev/README.md`](ReLev/README.md), [`Stomata/README.md`](Stomata/README.md) | The stage-1 generators themselves |

## Repository layout

- `PostAutoFFinder/`: stage 2, Java.
- `ReLev/`: stage 1 for the FPGA (a Git submodule).
- `Stomata/`: stage 1 for the GPU.
- `examples/toy/`: small synthetic genome, guides and candidates.
- `experiment.sh`: full-genome FPGA run, with either engine.
- `sgRNAs.txt`: example guide file with 128 guides.
- `docs/`: the documents listed above.

# Toy PostAutoFFinder example

A small, self-contained input set for exercising
`PostAutoFFinder.AutoOffTargetSearchAlign` in the default (`file`) candidate
mode, without needing a real genome or a stage-1 run.

## Contents

- `toy.fa` — two short records, `chr1` (348 bp) and `chr2` (359 bp), of random
  sequence with eight guide sites planted into it.
- `guides.txt` — two guides. Guide IDs in the candidate files are the
  zero-based line indexes: `0` = `GAGTCCGAGCAGAAGAAGAANGG`,
  `1` = `TCTTTTATTTCGTTGAGCAGNGG`.
- `candidates/chr{1,2}_{fw,rc}.txt` — candidate end positions, one
  `<end-position>:<guide-id>` per line, as a stage-1 scan would emit them.
  Positions are relative to the forward or reverse-complement split sequence,
  not to genomic coordinates.
- `make_example.py` — the generator, if you want different guides, site counts,
  or edit profiles.

## Planted sites

| Chromosome | Guide | Offset | Strand | Perturbation |
| --- | --- | --- | --- | --- |
| chr1 | 0 | 50 | + | exact |
| chr1 | 0 | 129 | + | 1 mismatch |
| chr1 | 0 | 197 | + | 3 mismatches |
| chr1 | 1 | 275 | + | 2 mismatches |
| chr2 | 1 | 61 | − | exact (planted as reverse complement) |
| chr2 | 1 | 136 | + | 1 DNA bulge (deletion) |
| chr2 | 1 | 212 | + | 1 RNA bulge (insertion) |
| chr2 | 0 | 286 | + | 4 mismatches |

PAMs are realized as `AGG`.

## Run it

```bash
javac -d bin PostAutoFFinder/*.java
java -cp bin PostAutoFFinder.AutoOffTargetSearchAlign \
  examples/toy/toy.fa examples/toy/guides.txt examples/toy/out \
  6 6 4 2 4 false 50 NGG false examples/toy/candidates
```

The first run creates `examples/toy/toy_split/` and
`examples/toy/toy_split_rc/` next to the FASTA and reuses them afterwards.
Results land in `examples/toy/out.csv`; all eight planted sites should appear,
with the bulge sites reported as `#Bulges 1` and the minus-strand site as
`chr2,-`.

## Regenerate

```bash
python3 examples/toy/make_example.py examples/toy
```

#!/usr/bin/env python3
"""Generate a toy PostAutoFFinder example: FASTA, guide file, candidate files.

Candidate files mimic a stage-1 (ReLev/Stomata) scan: lines of
"<end-position>:<guide-id>", positions relative to the forward or
reverse-complement split sequence.
"""
import os, random, sys

OUT = sys.argv[1]
random.seed(7)

GUIDES = [
    "GAGTCCGAGCAGAAGAAGAANGG",
    "TCTTTTATTTCGTTGAGCAGNGG",
]
PAM_LEN = 3
MAX_EDITS = 6

COMP = str.maketrans("ACGTN", "TGCAN")
def rc(s): return s.translate(COMP)[::-1]
def rnd(n): return "".join(random.choice("ACGT") for _ in range(n))

def site(guide, mismatches=0, deletion=False, insertion=False):
    """Realize a guide as DNA: resolve N in PAM, then perturb the protospacer."""
    proto = list(guide[:-PAM_LEN])
    pam = "AGG"                      # concrete NGG
    for pos in random.sample(range(len(proto)), mismatches):
        proto[pos] = random.choice([b for b in "ACGT" if b != proto[pos]])
    if deletion:
        del proto[len(proto) // 2]           # DNA bulge on the guide side
    if insertion:
        proto.insert(len(proto) // 2, random.choice("ACGT"))
    return "".join(proto) + pam

# chr1: on-target + progressively noisier off-targets for guide 0
# chr2: sites for guide 1, including bulges, plus one on the minus strand
PLAN = {
    "chr1": [(0, dict()), (0, dict(mismatches=1)), (0, dict(mismatches=3)),
             (1, dict(mismatches=2))],
    "chr2": [(1, dict()), (1, dict(deletion=True)), (1, dict(insertion=True)),
             (0, dict(mismatches=4))],
}
MINUS_STRAND = {("chr2", 0)}   # (chrom, index in PLAN) planted as revcomp

seqs, planted = {}, {}
for chrom, entries in PLAN.items():
    parts, notes = [], []
    for i, (gid, kw) in enumerate(entries):
        parts.append(rnd(random.randint(40, 70)))
        s = site(GUIDES[gid], **kw)
        if (chrom, i) in MINUS_STRAND:
            s = rc(s)
        notes.append((gid, len(" ".join([]) ) + sum(len(p) for p in parts), s, kw,
                      (chrom, i) in MINUS_STRAND))
        parts.append(s)
    parts.append(rnd(50))
    seqs[chrom] = "".join(parts)
    planted[chrom] = notes

os.makedirs(f"{OUT}/toy_split", exist_ok=True)
os.makedirs(f"{OUT}/toy_split_rc", exist_ok=True)
os.makedirs(f"{OUT}/candidates", exist_ok=True)

with open(f"{OUT}/toy.fa", "w") as fh:
    for chrom, s in seqs.items():
        fh.write(f">{chrom}\n")
        for i in range(0, len(s), 60):
            fh.write(s[i:i+60] + "\n")

with open(f"{OUT}/guides.txt", "w") as fh:
    fh.write("\n".join(GUIDES) + "\n")

def scan(text, guide, gid):
    """Report end positions where guide plausibly ends: PAM-anchored, loose
    Hamming prefilter over a window -- i.e. what an automaton stage emits."""
    hits = []
    core = guide[:-PAM_LEN]
    for end in range(len(core) + PAM_LEN, len(text) + 1):
        win = text[end - len(core) - PAM_LEN:end]
        if win[-2:] != "GG":
            continue
        mm = sum(1 for a, b in zip(core, win[:len(core)]) if a != b)
        if mm <= MAX_EDITS:
            hits.append((end, gid))
    # bulge-tolerant pass: allow the window to be +/-1 long
    for shift in (-1, 1):
        for end in range(len(core) + PAM_LEN, len(text) + 1):
            start = end - len(core) - PAM_LEN + shift
            if start < 0:
                continue
            win = text[start:end]
            if win[-2:] != "GG":
                continue
            body = win[:-PAM_LEN]
            mm = sum(1 for a, b in zip(core, body) if a != b)
            if mm <= MAX_EDITS:
                hits.append((end, gid))
    return hits

counts = {}
for chrom, s in seqs.items():
    for strand, text in (("fw", s), ("rc", rc(s))):
        with open(f"{OUT}/toy_split{'_rc' if strand == 'rc' else ''}/{chrom}.txt", "w") as fh:
            fh.write(text + "\n")
        hits = sorted({h for gid, g in enumerate(GUIDES) for h in scan(text, g, gid)})
        with open(f"{OUT}/candidates/{chrom}_{strand}.txt", "w") as fh:
            for end, gid in hits:
                fh.write(f"{end}:{gid}\n")
        counts[f"{chrom}_{strand}"] = len(hits)

print("sequence lengths:", {c: len(s) for c, s in seqs.items()})
print("candidate counts:", counts)
for chrom, notes in planted.items():
    for gid, off, s, kw, minus in notes:
        print(f"  {chrom} guide{gid} at {off}-{off+len(s)} "
              f"{'(-)' if minus else '(+)'} {kw or 'exact'}")

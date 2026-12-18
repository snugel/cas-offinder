# Bulge coordinate regression test

This directory demonstrates a bug in the Cas-OFFinder 3.0.0 betas: when a
search allows bulges, the reported `Location` of a hit on the `-` strand is
wrong, and some crRNA/DNA sequences are printed incorrectly. It also shows
that the fix on this branch resolves it.

The test needs no reference genome download and no network: it plants known
off-target sites in a small synthetic genome and checks that Cas-OFFinder
reports them where they actually are.

Reported upstream as [issue #46](https://github.com/snugel/cas-offinder/issues/46).

## Quick start

```sh
sudo apt install cmake opencl-headers ocl-icd-opencl-dev pocl-opencl-icd
./run_comparison.sh
```

That builds three revisions in throwaway git worktrees and checks each one.
Expected result:

```
1b7d803      1b7d803   FAIL -- 404 rows checked, 180 bad, 26 planted sites missing, 10/12 cases failed
8a577ca      8a577ca   FAIL -- 404 rows checked, 180 bad, 13 planted sites missing, 10/12 cases failed
HEAD         c87223a   PASS -- 392 rows checked, 0 bad, 0 planted sites missing, 0/12 cases failed
```

- `1b7d803` is tag `3.0.0b3`, the most recent beta release.
- `8a577ca` is *fix offset bug (#49)*, the previous attempt at this bug. It
  halves the number of planted sites that go unreported, but fixes none of the
  malformed rows — see [What 8a577ca does](#what-8a577ca-does) below.
- `HEAD` is this branch.

To check a binary you already have:

```sh
python3 verify.py /path/to/cas-offinder
```

Add `--device G` to test a GPU build; the default is `C` (CPU). The 404 rows
above are not a target to hit — the count depends on the revision, since
3.0.0b3 emits duplicate rows that the fix removes.

## What is being checked

`verify.py` applies two independent checks. Neither one consults
Cas-OFFinder's own idea of where a hit is, so this is a real test rather than a
change-detector: it would have failed on 3.0.0b3 the day that release was cut.

**Consistency** — every output row must describe itself truthfully:

- the `DNA` column, with gaps removed, must be exactly the sequence sitting in
  the genome at the reported `Chromosome`/`Location`, reverse-complemented when
  `Direction` is `-`;
- the `crRNA` column, with gaps removed, must be the guide from the input file;
- the gap counts in both columns must agree with `Bulge Type` and `Bulge Size`
  (a DNA bulge gaps the crRNA, an RNA bulge gaps the DNA);
- lowercase bases must mark exactly the positions that mismatch under IUPAC
  ambiguity codes, and there must be as many of them as `Mismatches` says.

**Recall** — every site planted in the genome must be reported, at its true
coordinate with 0 mismatches, whenever the case's bulge parameters allow it to
be found at all.

The second check is what makes the first meaningful. A tool could pass the
consistency check by reporting nothing; it could pass the recall check by
reporting every position in the genome. Passing both means the hits are found
*and* described correctly.

## Files

| File | Purpose |
|---|---|
| `run_comparison.sh` | Builds revisions in temporary worktrees and verifies each |
| `verify.py` | Runs one binary over every case and checks its output |
| `cases.tsv` | The search parameter combinations to test |
| `make_genome.py` | Regenerates the genome; committed output means you need not run it |
| `genome/test_genome.fa` | Two 8 kb chromosomes with planted off-target sites |
| `genome/planted_sites.tsv` | Ground truth: where each site is and what it should look like |

`run_comparison.sh` never touches your working tree — each revision is built
from a detached `git worktree`, so uncommitted changes are ignored and nothing
is checked out over your files. Set `CASOFFINDER_TEST_WORK=/some/dir` to keep
the builds and raw output instead of discarding them.

## The genome

`chr1` carries a forward-PAM target (SpCas9, `NNN...NRG`) and `chr2` a
reversed-PAM target (Cas12a, `TTTV...`), because the two take different code
paths. Each chromosome has ten planted sites — exact, DNA bulge of size 1 and
2, RNA bulge of size 1 and 2, each on both strands — spaced 600 bp apart on a
random background.

A *DNA bulge of size n* is the on-target sequence with n extra bases inserted
into the protospacer: the DNA has more bases than the guide, so the crRNA is
printed with n gaps. An *RNA bulge of size n* has n bases deleted, so the DNA
is printed with n gaps.

`genome/planted_sites.tsv` records each site's true coordinate. Note that for a
`-` strand site the coordinate is the leftmost genomic position of the match,
as Cas-OFFinder reports it, not the PAM-proximal end.

## What goes wrong

Searching `chr1` with a max DNA bulge of 1 and no RNA bulges, 3.0.0b3 reports
the planted exact match at 900 as being at 901:

```
case                           rows    bad missing    result
SpCas9 D=1 R=0                   15      1      1      FAIL
    bad row: X - size=0 chr1 @chr1:901
             crRNA TTTGTGGTTAAGGAAAGCGGNRG
             DNA   TTTGTGGTTAAGGAAAGCGGAGG
             -> DNA column is not at the reported Location (genome has it at 900, so Location is off by +1)
    not reported: planted X bulge size 0 at chr1:900 (-)
```

The error is not a constant. It depends on the *max* DNA bulge size — the
input parameter — as well as the bulge size of the hit itself, so the same
off-target shifts as you widen the search. For a forward PAM the amount added
to a `-` strand coordinate is:

| Bulge Type | Error in reported Location |
|---|---|
| `X` | `+ max_dna_bulge` |
| `DNA` | `+ max_dna_bulge − bulge_size` |
| `RNA` | `+ max_dna_bulge + bulge_size` |

`+` strand hits are unaffected. The `DNA` row explains why the bug can hide:
when `bulge_size == max_dna_bulge` the error is zero, so a DNA-bulge-only spot
check at max bulge 2 looks correct.

### Cause

`compareAll()` in `cas-offinder.cpp` used one variable, `offset`, for two
unrelated jobs: the number of padding `N`s to trim off the printed sequences,
and the amount to add to the reported coordinate. Those coincide only on the
`+` strand.

The padding is prepended to the compare string in *pattern* coordinates, so it
sits at the left edge of the match window. For a `-` strand hit the window is
reverse-complemented before trimming, so the trimmed padding is at the genomic
*right* edge and the reported start needs no adjustment at all — but the full
forward-strand offset was added anyway.

Two further defects fell out of the same confusion, and the fix clears both:

- A reversed PAM (Cas12a) with a DNA bulge never had its padding trimmed —
  only the `bulge_size == 0` case was handled — so `crRNA` and `DNA` were
  printed `max_dna_bulge − bulge_size` characters too long. This affected
  **both** strands, so Cas12a DNA-bulge output was wrong even on `+`.
- The unbulged compare string was registered once per bulge size, so every
  exact match was reported `max_dna_bulge` times. This is why the fix reports
  392 rows where 3.0.0b3 reports 404: the 12 extra rows are duplicates, not
  lost hits.

### What 8a577ca does

[PR #49](https://github.com/snugel/cas-offinder/pull/49) identified the right
symptom but treats a `-` strand *hit* as a reversed *PAM*, conflating a
property of the pattern with a property of the hit. That does zero the
coordinate offset, but it also changes how the sequences are sliced, so bulge
coordinates stay wrong and the printed sequences become malformed:

```
3.0.0b3 : X  TTTGTGGTTAAGGAAAGCGGNRG  TTTGTGGTTAAGGAAAGCGGAGG  chr1  901  -   <- coordinate wrong
8a577ca : X  NTTTGTGGTTAAGGAAAGCGGNR  CTTTGTGGTTAAGGAAAGCGGAG  chr1  900  -   <- sequences wrong
HEAD    : X  TTTGTGGTTAAGGAAAGCGGNRG  TTTGTGGTTAAGGAAAGCGGAGG  chr1  900  -
```

Note that `8a577ca`'s crRNA is the guide with an `N` shifted onto the front and
the final `G` lost off the end, and that its `DNA` column no longer matches the
coordinate it is reported at. The PR description shows clean sequences for this
row, which the built binary does not reproduce.

## Adding cases

`cases.tsv` is tab-separated: name, pattern, guide, max DNA bulge, max RNA
bulge, mismatches. The name selects which chromosome's planted sites the recall
check expects (`SpCas9` → `chr1`, `Cas12a` → `chr2`); any other name is checked
against every chromosome. To test a different guide, plant it with
`make_genome.py` first, since the recall check only knows about sites listed in
`planted_sites.tsv`.

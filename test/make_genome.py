#!/usr/bin/env python3
"""Generate the synthetic test genome and its ground-truth site list.

The output is committed to the repository, so you do not need to run this --
it exists to document how the genome was built and to let you regenerate it
byte-for-byte. The PRNG is a hand-rolled LCG rather than `random` so that the
output does not depend on the Python version.

  python3 make_genome.py            # rewrites genome/test_genome.fa + planted_sites.tsv

Each chromosome carries one planted site per (bulge type, bulge size, strand)
combination, on a random background. A "DNA bulge of size n" is the on-target
sequence with n extra bases inserted into the protospacer (the DNA has more
bases than the guide); an "RNA bulge of size n" has n bases deleted.
"""

import os

HERE = os.path.dirname(os.path.abspath(__file__))

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


class Lcg:
    """Numerical Recipes LCG -- small, and identical on every platform."""

    def __init__(self, seed):
        self.state = seed

    def base(self):
        self.state = (1664525 * self.state + 1013904223) % (2 ** 32)
        return "ACGT"[(self.state >> 16) & 3]


# (chromosome, PAM orientation, on-target sequence as it appears in the genome)
# chr1 exercises a forward PAM (SpCas9, NNN...NRG); the protospacer comes first.
# chr2 exercises a reversed PAM (Cas12a, TTTV...); the PAM comes first.
TARGETS = {
    "chr1": "TTTGTGGTTAAGGAAAGCGG" + "AGG",
    "chr2": "TTTA" + "GCTAGCTAGGATCCTTGACAAAT",
}
# Where the protospacer starts within the on-target sequence, i.e. the first
# position at which it is biologically sensible to place a bulge.
PROTOSPACER_START = {"chr1": 0, "chr2": 4}

SPACING = 600
FIRST_SITE = 300
CHR_LEN = 8000


def variants(site, pstart):
    """Yield (bulge type, bulge size, sequence) for the planted variants."""
    mid = pstart + 8  # a position comfortably inside the protospacer
    yield ("X", 0, site)
    for n in (1, 2):
        # Extra bases in the DNA -> the crRNA must gap -> "DNA" bulge.
        yield ("DNA", n, site[:mid] + "C" * n + site[mid:])
        # Missing bases in the DNA -> the DNA must gap -> "RNA" bulge.
        yield ("RNA", n, site[:mid] + site[mid + n:])


def main():
    rng = Lcg(20210729)
    fasta = {}
    planted = []
    for chrom, site in TARGETS.items():
        seq = [rng.base() for _ in range(CHR_LEN)]
        pos = FIRST_SITE
        for btype, size, variant in variants(site, PROTOSPACER_START[chrom]):
            for strand in ("+", "-"):
                planted_seq = variant if strand == "+" else rc(variant)
                seq[pos:pos + len(planted_seq)] = list(planted_seq)
                planted.append((chrom, pos, strand, btype, size, planted_seq))
                pos += SPACING
        fasta[chrom] = "".join(seq)

    os.makedirs(os.path.join(HERE, "genome"), exist_ok=True)
    with open(os.path.join(HERE, "genome", "test_genome.fa"), "w") as fh:
        for chrom, seq in fasta.items():
            fh.write(">%s\n" % chrom)
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")

    with open(os.path.join(HERE, "genome", "planted_sites.tsv"), "w") as fh:
        fh.write("#Chromosome\tLocation\tDirection\tBulge Type\tBulge Size\tSequence\n")
        for row in planted:
            fh.write("\t".join(str(x) for x in row) + "\n")

    print("wrote genome/test_genome.fa (%d chromosomes, %d bp each)"
          % (len(fasta), CHR_LEN))
    print("wrote genome/planted_sites.tsv (%d sites)" % len(planted))


if __name__ == "__main__":
    main()

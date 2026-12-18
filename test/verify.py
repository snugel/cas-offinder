#!/usr/bin/env python3
"""Check that a cas-offinder binary reports bulge hits correctly.

    python3 verify.py /path/to/cas-offinder [--device C] [--keep-output DIR]

Runs the binary over every case in cases.tsv against genome/test_genome.fa and
checks each output row two ways:

  consistency -- every row must describe itself truthfully: the DNA column,
                 with gaps removed, must be exactly what sits in the genome at
                 the reported Location on the reported Direction; the crRNA
                 column must be the guide; the gaps, Bulge Size and Mismatches
                 columns must agree with the sequences.

  recall      -- every site planted in the genome (genome/planted_sites.tsv)
                 must be reported, at its true coordinate, with 0 mismatches,
                 whenever the case's bulge parameters allow it to be found.

Neither check consults cas-offinder's own notion of where a hit is, so this is
an independent test rather than a change-detector. Exits non-zero if any case
fails.
"""

import argparse
import collections
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GENOME_FA = os.path.join(HERE, "genome", "test_genome.fa")
PLANTED = os.path.join(HERE, "genome", "planted_sites.tsv")
CASES = os.path.join(HERE, "cases.tsv")

COMP = str.maketrans("ACGTacgt", "TGCAtgca")

# Which bases each IUPAC code in a crRNA accepts.
IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "K": "GT", "M": "AC", "W": "AT", "S": "CG",
    "H": "ACT", "B": "CGT", "V": "ACG", "D": "AGT", "N": "ACGT",
}


def rc(s):
    return s.translate(COMP)[::-1]


def load_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def load_tsv(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            rows.append(line.rstrip("\n").split("\t"))
    return rows


Row = collections.namedtuple(
    "Row", "id btype crrna dna chrom loc direction mismatches bulge_size")


def run_case(binary, device, genome, pattern, guide, dna_bulge, rna_bulge,
             mismatches, workdir):
    """Run one case and return (rows, stderr). Raises on a non-zero exit."""
    infile = os.path.join(workdir, "input.txt")
    with open(infile, "w") as fh:
        fh.write("%s\n%s %s %s\n%s %s\n"
                 % (genome, pattern, dna_bulge, rna_bulge, guide, mismatches))
    proc = subprocess.run([binary, infile, device, "-"],
                          capture_output=True, text=True, timeout=1800)
    if proc.returncode != 0:
        raise RuntimeError("cas-offinder exited %d\n%s"
                           % (proc.returncode, proc.stderr))
    rows = []
    for line in proc.stdout.split("\n"):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        if len(f) != 9:
            continue
        rows.append(Row(f[0], f[1], f[2], f[3], f[4], int(f[5]), f[6],
                        int(f[7]), int(f[8])))
    return rows, proc.stdout


def check_row(row, fasta, guide):
    """Return a list of reasons this row contradicts itself or the genome."""
    bad = []
    crrna, dna = row.crrna.upper(), row.dna

    if len(crrna) != len(dna):
        # Nothing else can be interpreted if the alignment is not square.
        return ["crRNA (%d bp) and DNA (%d bp) differ in length"
                % (len(crrna), len(dna))]

    # 1. The DNA column must be what is actually in the genome at Location.
    bases = dna.replace("-", "").upper()
    if row.chrom not in fasta:
        bad.append("unknown chromosome %r" % row.chrom)
    else:
        chrseq = fasta[row.chrom]
        want = bases if row.direction == "+" else rc(bases)
        found = chrseq[row.loc:row.loc + len(want)]
        if found != want:
            # Where does this sequence actually live? Helps read the failure.
            true = chrseq.find(want)
            where = ("genome has it at %d, so Location is off by %+d"
                     % (true, row.loc - true)) if true >= 0 else \
                    "this sequence is not in the genome at all"
            bad.append("DNA column is not at the reported Location (%s)" % where)

    # 2. The crRNA column must be the guide, with gaps for a DNA bulge.
    if crrna.replace("-", "") != guide.upper():
        bad.append("crRNA column is not the guide (got %r)" % row.crrna)

    # 3. Gaps must agree with Bulge Type and Bulge Size.
    crrna_gaps, dna_gaps = crrna.count("-"), dna.count("-")
    expected = {"X": (0, 0),
                "DNA": (row.bulge_size, 0),
                "RNA": (0, row.bulge_size)}.get(row.btype)
    if expected is None:
        bad.append("unknown Bulge Type %r" % row.btype)
    elif (crrna_gaps, dna_gaps) != expected:
        bad.append("%s bulge of size %d should have %d crRNA / %d DNA gaps, "
                   "has %d / %d" % (row.btype, row.bulge_size, expected[0],
                                    expected[1], crrna_gaps, dna_gaps))
    if row.btype == "X" and row.bulge_size != 0:
        bad.append("Bulge Type X with Bulge Size %d" % row.bulge_size)
    if row.btype != "X" and row.bulge_size == 0:
        bad.append("Bulge Type %s with Bulge Size 0" % row.btype)

    # 4. Lowercase marks mismatches; it must match both the Mismatches column
    #    and an independent comparison of the two aligned sequences.
    lowered = sum(1 for c in dna if c.islower())
    if lowered != row.mismatches:
        bad.append("%d lowercase bases but Mismatches says %d"
                   % (lowered, row.mismatches))
    for i, (p, b) in enumerate(zip(crrna, dna)):
        if p == "-" or b == "-":
            continue
        if p not in IUPAC:
            bad.append("crRNA position %d is %r, not an IUPAC code" % (i, p))
            break
        is_mismatch = b.upper() not in IUPAC[p]
        if is_mismatch != b.islower():
            bad.append("position %d (%s vs %s) is %s but is %s"
                       % (i, p, b, "a mismatch" if is_mismatch else "a match",
                          "lowercase" if b.islower() else "uppercase"))
            break

    return bad


def check_recall(rows, planted, dna_bulge, rna_bulge, chroms):
    """Return a list of planted sites the run should have found but did not."""
    seen = {(r.chrom, r.loc, r.direction, r.btype, r.bulge_size)
            for r in rows if r.mismatches == 0}
    missing = []
    for chrom, loc, direction, btype, size, _seq in planted:
        loc, size = int(loc), int(size)
        if chrom not in chroms:
            continue
        # Only expect a site the current bulge parameters can actually reach.
        if btype == "DNA" and size > dna_bulge:
            continue
        if btype == "RNA" and size > rna_bulge:
            continue
        if (chrom, loc, direction, btype, size) not in seen:
            missing.append((chrom, loc, direction, btype, size))
    return missing


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("binary", help="path to the cas-offinder executable")
    ap.add_argument("--device", default="C",
                    help="cas-offinder device type: C, G or A (default: C)")
    ap.add_argument("--keep-output", metavar="DIR",
                    help="also write each case's raw output to DIR")
    ap.add_argument("--quiet", action="store_true",
                    help="only print the per-case summary lines")
    args = ap.parse_args()

    fasta = load_fasta(GENOME_FA)
    planted = load_tsv(PLANTED)
    cases = load_tsv(CASES)

    workdir = os.path.join(HERE, ".work")
    os.makedirs(workdir, exist_ok=True)
    if args.keep_output:
        os.makedirs(args.keep_output, exist_ok=True)

    total_bad = total_missing = total_rows = 0
    failed_cases = 0

    print("%-28s %6s %6s %6s %9s" % ("case", "rows", "bad", "missing", "result"))
    print("-" * 60)

    for name, pattern, guide, dna_bulge, rna_bulge, mismatches in cases:
        dna_bulge, rna_bulge = int(dna_bulge), int(rna_bulge)
        label = "%s D=%s R=%s" % (name, dna_bulge, rna_bulge)
        try:
            rows, raw = run_case(args.binary, args.device, GENOME_FA, pattern,
                                 guide, dna_bulge, rna_bulge, mismatches,
                                 workdir)
        except Exception as exc:                      # noqa: BLE001
            print("%-28s %6s %6s %6s %9s" % (label, "-", "-", "-", "ERROR"))
            print("    %s" % exc)
            failed_cases += 1
            continue

        if args.keep_output:
            with open(os.path.join(args.keep_output,
                                   "%s_D%d_R%d.txt" % (name, dna_bulge, rna_bulge)),
                      "w") as fh:
                fh.write(raw)

        # cases.tsv names the chromosome a case's guide was planted on.
        chroms = {"SpCas9": {"chr1"}, "Cas12a": {"chr2"}}.get(name, set(fasta))

        bad = [(r, check_row(r, fasta, guide.replace("-", ""))) for r in rows]
        bad = [(r, reasons) for r, reasons in bad if reasons]
        missing = check_recall(rows, planted, dna_bulge, rna_bulge, chroms)

        total_rows += len(rows)
        total_bad += len(bad)
        total_missing += len(missing)
        ok = not bad and not missing
        if not ok:
            failed_cases += 1
        print("%-28s %6d %6d %6d %9s"
              % (label, len(rows), len(bad), len(missing),
                 "ok" if ok else "FAIL"))

        if not args.quiet:
            for row, reasons in bad:
                print("    bad row: %s %s size=%d %s @%s:%d"
                      % (row.btype, row.direction, row.bulge_size, row.chrom,
                         row.chrom, row.loc))
                print("             crRNA %s" % row.crrna)
                print("             DNA   %s" % row.dna)
                for reason in reasons:
                    print("             -> %s" % reason)
            for chrom, loc, direction, btype, size in missing:
                print("    not reported: planted %s bulge size %d at %s:%d (%s)"
                      % (btype, size, chrom, loc, direction))

    print("-" * 60)
    print("%d rows checked, %d bad, %d planted sites missing, %d/%d cases failed"
          % (total_rows, total_bad, total_missing, failed_cases, len(cases)))
    return 1 if failed_cases else 0


if __name__ == "__main__":
    sys.exit(main())

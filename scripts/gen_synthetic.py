#!/usr/bin/env python3
"""Generate a labelled synthetic protein benchmark set for R5 DuoMer.

The data is synthetic: it exercises the algorithm and produces *relative*
ranking metrics. It is not a substitute for a curated ortholog benchmark.

Layout of the output directory:

    db.faa       protein database (families + random negatives)
    query.faa    one query per family (the family founder sequence)
    labels.tsv   id, family, role

Example:
    python scripts/gen_synthetic.py --out data/synthetic --families 200
"""

import argparse
import os
import random

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"

# residues that share an R5 class (see docs/algorithm.md)
R5_SWAP = {
    "D": "E", "E": "D", "K": "R", "R": "K", "H": "C", "C": "H",
    "A": "L", "L": "A", "M": "Q", "Q": "M",
    "V": "I", "I": "V", "F": "W", "W": "F", "Y": "T", "T": "Y",
    "N": "G", "G": "S", "S": "N",
}


def random_protein(rng, length):
    return "".join(rng.choice(ALPHABET) for _ in range(length))


def mutate(sequence, every, rng):
    out = []
    for index, residue in enumerate(sequence):
        if index % every == 0:
            replacement = rng.choice(ALPHABET)
            while replacement == residue:
                replacement = rng.choice(ALPHABET)
            out.append(replacement)
        else:
            out.append(residue)
    return "".join(out)


def class_swap_prefix(sequence, prefix):
    return "".join(
        R5_SWAP.get(residue, residue) if index < prefix else residue
        for index, residue in enumerate(sequence)
    )


def write_fasta(path, records, width=60):
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in records:
            handle.write(">" + header + "\n")
            for start in range(0, len(sequence), width):
                handle.write(sequence[start:start + width] + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="data/synthetic")
    parser.add_argument("--families", type=int, default=200)
    parser.add_argument("--negatives", type=int, default=400)
    parser.add_argument("--length", type=int, default=300)
    parser.add_argument("--seed", type=int, default=20261119)
    args = parser.parse_args()

    rng = random.Random(args.seed)
    os.makedirs(args.out, exist_ok=True)

    database = []
    queries = []
    labels = []

    for family in range(args.families):
        name = "fam%04d" % family
        base = random_protein(rng, args.length)
        members = [
            ("%s_base" % name, base, "exact"),
            ("%s_close" % name, mutate(base, 30, rng), "close"),
            ("%s_distant" % name, mutate(base, 8, rng), "distant"),
            ("%s_r5same" % name, class_swap_prefix(base, args.length * 3 // 5), "r5_same"),
        ]
        for identifier, sequence, role in members:
            database.append((identifier, sequence))
            labels.append((identifier, name, role))
        queries.append(("q_%s" % name, base))

    for index in range(args.negatives):
        identifier = "rand%04d" % index
        database.append((identifier, random_protein(rng, args.length)))
        labels.append((identifier, identifier, "negative"))

    rng.shuffle(database)
    write_fasta(os.path.join(args.out, "db.faa"), database)
    write_fasta(os.path.join(args.out, "query.faa"), queries)
    with open(os.path.join(args.out, "labels.tsv"), "w", encoding="utf-8", newline="\n") as handle:
        handle.write("target_id\tfamily\trole\n")
        for identifier, family, role in sorted(labels):
            handle.write("%s\t%s\t%s\n" % (identifier, family, role))

    print("wrote %d database proteins, %d queries, %d labels to %s"
          % (len(database), len(queries), len(labels), args.out))


if __name__ == "__main__":
    main()

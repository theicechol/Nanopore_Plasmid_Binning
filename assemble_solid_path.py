#!/usr/bin/env python3
"""One-off high-accuracy read consensus via a bidirectional solid de Bruijn path."""

import argparse
import gzip
from collections import Counter
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq


def reads(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for record in SeqIO.parse(handle, "fastq"):
            yield str(record.seq).upper()


def build_counts(path, k):
    counts = Counter()
    for sequence in reads(path):
        for strand in (sequence, str(Seq(sequence).reverse_complement())):
            counts.update(strand[i:i + k] for i in range(len(strand) - k + 1))
    return counts


def extend(seed, counts, minimum, maximum_steps):
    current = seed
    used = {seed}
    suffix = []
    closed = False
    ambiguous = []
    for position in range(maximum_steps):
        choices = sorted(((counts.get(current[1:] + base, 0), base, current[1:] + base)
                          for base in "ACGT"), reverse=True)
        choices = [choice for choice in choices if choice[0] >= minimum]
        if not choices:
            break
        if len(choices) > 1 and choices[1][0] >= choices[0][0] * 0.25:
            ambiguous.append((position, choices[0][0], choices[1][0]))
        support, base, following = choices[0]
        if following == seed:
            closed = True
            break
        if following in used:
            break
        used.add(following)
        suffix.append(base)
        current = following
    return "".join(suffix), used, closed, ambiguous


def assemble(path, k, minimum):
    if k < 1 or minimum < 1:
        raise ValueError("k and minimum support must both be positive")
    counts = build_counts(path, k)
    solid = {mer: count for mer, count in counts.items() if count >= minimum}
    candidates = [mer for mer in solid if max(mer.count(base) for base in "ACGT") < 0.70 * k]
    if not candidates:
        raise ValueError("No non-low-complexity solid k-mers at this support threshold")
    seed = max(candidates, key=solid.get)
    right, _, closed, right_ambiguous = extend(seed, solid, minimum, 200000)
    if closed:
        # Each visited k-mer contributes one base. The final k-1 bases repeat the start.
        sequence = (seed + right)[:len(right) + 1]
        return sequence, True, right_ambiguous, len(solid), solid[seed]
    reverse_seed = str(Seq(seed).reverse_complement())
    left_rc, _, _, left_ambiguous = extend(reverse_seed, solid, minimum, 200000)
    left = str(Seq(left_rc).reverse_complement())
    # left includes only sequence before the seed, in forward orientation.
    return left + seed + right, False, left_ambiguous + right_ambiguous, len(solid), solid[seed]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("fastq", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--k", type=int, default=81)
    parser.add_argument("--minimum", type=int, default=3)
    args = parser.parse_args()
    if args.output.exists() and args.output.samefile(args.fastq):
        parser.error("Output would overwrite the input FASTQ")
    sequence, circular, ambiguous, solid_count, seed_depth = assemble(args.fastq, args.k, args.minimum)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        f">{args.output.stem} topology={'circular' if circular else 'linear'} k={args.k} min_support={args.minimum}\n"
        + "\n".join(sequence[i:i + 80] for i in range(0, len(sequence), 80)) + "\n"
    )
    print({"length": len(sequence), "circular": circular, "ambiguous_branches": len(ambiguous),
           "solid_kmers": solid_count, "seed_depth": seed_depth, "first_branches": ambiguous[:10]})


if __name__ == "__main__":
    main()

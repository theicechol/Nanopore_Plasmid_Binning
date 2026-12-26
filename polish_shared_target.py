#!/usr/bin/env python3
import argparse
import gzip
from collections import Counter
from pathlib import Path

from Bio import Align, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

RC = str.maketrans("ACGT", "TGCA")


def canonical(value):
    reverse = value.translate(RC)[::-1]
    return min(value, reverse)


def records(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        yield from SeqIO.parse(handle, "fastq")


def polish(reference, source_paths, iterations=3, k=21, minimum_shared=10):
    selected = []
    seed_kmers = {canonical(reference[i:i + k]) for i in range(len(reference) - k + 1)}
    for path in source_paths:
        for record in records(path):
            sequence = str(record.seq).upper()
            shared = sum(canonical(sequence[i:i + k]) in seed_kmers for i in range(len(sequence) - k + 1))
            if shared >= minimum_shared:
                selected.append((record.id, sequence, record.letter_annotations["phred_quality"], Path(path).name))

    aligner = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-3,
                                    open_gap_score=-5, extend_gap_score=-1)
    final_stats = None
    for _ in range(iterations):
        base_votes = [Counter() for _ in reference]
        deletion_votes = [0.0 for _ in reference]
        depth = [0 for _ in reference]
        used = []
        for read_id, sequence, qualities, source in selected:
            orientations = [(sequence, qualities),
                            (sequence.translate(RC)[::-1], list(reversed(qualities)))]
            best = None
            for oriented, oriented_q in orientations:
                alignment = next(iter(aligner.align(reference, oriented)), None)
                if alignment is not None and (best is None or alignment.score > best[0].score):
                    best = (alignment, oriented, oriented_q)
            if best is None:
                continue
            alignment, oriented, oriented_q = best
            ref_span = alignment.aligned[0][-1][1] - alignment.aligned[0][0][0]
            if alignment.score < 100 or ref_span < 50:
                continue
            used.append((read_id, source, alignment.score, ref_span))
            # Biopython 1.78 uses path, newer releases expose a coordinate matrix.
            path = alignment.coordinates.T if hasattr(alignment, "coordinates") else alignment.path
            for (r0, q0), (r1, q1) in zip(path, path[1:]):
                dr, dq = r1 - r0, q1 - q0
                if dr and dq:
                    for offset in range(min(dr, dq)):
                        quality = max(1, min(50, oriented_q[q0 + offset]))
                        base_votes[r0 + offset][oriented[q0 + offset]] += quality
                        depth[r0 + offset] += 1
                elif dr:
                    weight = 30.0
                    for position in range(r0, r1):
                        deletion_votes[position] += weight
                        depth[position] += 1
        if not used:
            raise ValueError("No reads passed the alignment filters")
        pieces = []
        retained_depth = []
        agreements = []
        for position, old_base in enumerate(reference):
            votes = base_votes[position]
            total = sum(votes.values()) + deletion_votes[position]
            base, support = votes.most_common(1)[0] if votes else (old_base, 0)
            if deletion_votes[position] > support and deletion_votes[position] / total >= 0.70:
                continue
            pieces.append(base)
            retained_depth.append(depth[position])
            agreements.append(support / total if total else 0.0)
        reference = "".join(pieces)
        final_stats = (used, retained_depth, agreements)
    return reference, selected, final_stats


def main():
    parser = argparse.ArgumentParser(description="Polish a linear seed read and report per-base support")
    parser.add_argument("seed_fastq", type=Path)
    parser.add_argument("seed_id")
    parser.add_argument("output", type=Path)
    parser.add_argument("fastq", nargs="+", type=Path)
    args = parser.parse_args()
    for output in (args.output, args.output.with_suffix(".coverage.tsv"), args.output.with_suffix(".reads.tsv")):
        if output.exists() and any(output.samefile(path) for path in (args.seed_fastq, *args.fastq)):
            parser.error(f"Output would overwrite an input file: {output}")
    seed = next((record for record in records(args.seed_fastq) if record.id == args.seed_id), None)
    if seed is None:
        parser.error(f"Seed read {args.seed_id!r} was not found in {args.seed_fastq}")
    consensus, selected, (used, depth, agreement) = polish(str(seed.seq).upper(), args.fastq)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(SeqRecord(Seq(consensus), id=args.output.stem, description="linear consensus"), args.output, "fasta")
    with open(args.output.with_suffix(".coverage.tsv"), "w") as handle:
        handle.write("position\tbase\tdepth\tagreement\n")
        for position, (base, dep, agree) in enumerate(zip(consensus, depth, agreement), 1):
            handle.write(f"{position}\t{base}\t{dep}\t{agree:.5f}\n")
    with open(args.output.with_suffix(".reads.tsv"), "w") as handle:
        handle.write("read_id\tsource\talignment_score\treference_span\n")
        for row in used:
            handle.write("\t".join(map(str, row)) + "\n")
    print({"selected": len(selected), "used": len(used), "length": len(consensus),
           "minimum_depth": min(depth), "median_depth": sorted(depth)[len(depth)//2],
           "minimum_agreement": min(agreement), "bases_below_0.8": sum(x < .8 for x in agreement)})


if __name__ == "__main__":
    main()

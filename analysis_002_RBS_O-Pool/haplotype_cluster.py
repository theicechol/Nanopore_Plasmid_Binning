#!/usr/bin/env python3
"""Split near-full-length reads by recurrent k-mer haplotypes using PCA and k-means."""

import gzip
from collections import Counter
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq


FASTQ = Path(r"C:\Users\cholp\Downloads\002_RBS_O-Pool_reads.fastq.gz")
OUT = Path(__file__).resolve().parent
K = 15


def canonical_kmers(sequence):
    text = str(sequence).upper()
    reverse = str(Seq(text).reverse_complement())
    return {min(text[i:i + K], reverse[len(text) - i - K:len(text) - i]) for i in range(len(text) - K + 1)}


with gzip.open(FASTQ, "rt") as handle:
    all_records = list(SeqIO.parse(handle, "fastq"))

records = [record for record in all_records if 2350 <= len(record.seq) <= 2750]
sets = [canonical_kmers(record.seq) for record in records]
counts = Counter(kmer for read in sets for kmer in read)

# Recurrent but non-universal k-mers encode true haplotypes; singletons mostly encode
# basecalling errors and universal k-mers encode the shared plasmid backbone.
minimum = max(5, round(len(records) * 0.01))
maximum = len(records) - minimum
features = sorted(kmer for kmer, count in counts.items() if minimum <= count <= maximum)
matrix = np.zeros((len(records), len(features)), dtype=np.float32)
lookup = {kmer: column for column, kmer in enumerate(features)}
for row, read in enumerate(sets):
    for kmer in read:
        column = lookup.get(kmer)
        if column is not None:
            matrix[row, column] = 1

matrix -= matrix.mean(axis=0)
u, singular, _ = np.linalg.svd(matrix, full_matrices=False)
scores = u[:, :5] * singular[:5]

# Deterministic two-means, seeded at opposite ends of the dominant first component.
centers = np.vstack([scores[np.argmin(scores[:, 0])], scores[np.argmax(scores[:, 0])]])
for _ in range(100):
    distances = ((scores[:, None, :] - centers[None, :, :]) ** 2).sum(axis=2)
    labels = distances.argmin(axis=1)
    updated = np.vstack([scores[labels == label].mean(axis=0) for label in range(2)])
    if np.allclose(updated, centers):
        break
    centers = updated

with (OUT / "haplotype_cluster_summary.tsv").open("w") as handle:
    handle.write("cluster\treads\tmedian_length\tmedian_qscore\tmedoid_length\tmedoid_qscore\n")
    for label in range(2):
        members = np.flatnonzero(labels == label)
        distances = ((scores[members] - centers[label]) ** 2).sum(axis=1)
        # Select a central, high-quality molecule whose length is close to the
        # cluster median so that a truncated read is not reported as the plasmid.
        median_length = float(np.median([len(records[i].seq) for i in members]))
        central = members[np.argsort(distances)[:max(10, len(members) // 3)]]
        shortlist = [i for i in central if abs(len(records[i].seq) - median_length) <= max(30, median_length * 0.02)]
        medoid = max(shortlist or list(central), key=lambda i: np.mean(records[i].letter_annotations["phred_quality"]))
        qscores = [np.mean(records[i].letter_annotations["phred_quality"]) for i in members]
        handle.write(
            f"{label + 1}\t{len(members)}\t{int(np.median([len(records[i].seq) for i in members]))}"
            f"\t{np.median(qscores):.2f}\t{len(records[medoid].seq)}"
            f"\t{np.mean(records[medoid].letter_annotations['phred_quality']):.2f}\n"
        )
        representative = records[medoid][:]
        representative.id = f"plasmid_haplotype_{label + 1}_representative"
        representative.description = f"high-quality PCA/k-means medoid; cluster_reads={len(members)}"
        SeqIO.write(representative, OUT / f"plasmid_haplotype_{label + 1}_representative.fasta", "fasta")

with (OUT / "haplotype_cluster_diagnostics.txt").open("w") as handle:
    handle.write(f"full_length_reads\t{len(records)}\n")
    handle.write(f"recurrent_variable_kmers\t{len(features)}\n")
    variance = singular ** 2 / max(1, len(records) - 1)
    handle.write(f"pc1_variance_fraction\t{variance[0] / variance.sum():.4f}\n")
    handle.write(f"pc2_variance_fraction\t{variance[1] / variance.sum():.4f}\n")
    separation = np.linalg.norm(centers[0] - centers[1])
    within = np.sqrt(np.mean([np.sum((scores[i] - centers[labels[i]]) ** 2) for i in range(len(records))]))
    handle.write(f"center_separation\t{separation:.4f}\n")
    handle.write(f"within_cluster_rms\t{within:.4f}\n")
    handle.write(f"separation_to_within_ratio\t{separation / within:.4f}\n")

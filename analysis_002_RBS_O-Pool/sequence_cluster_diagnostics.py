#!/usr/bin/env python3
"""Diagnose two sequence families among near-full-length plasmid reads."""

import gzip
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq


FASTQ = Path(r"C:\Users\cholp\Downloads\002_RBS_O-Pool_reads.fastq.gz")
OUT = Path(__file__).resolve().parent
K = 13


def kmers(sequence):
    sequence = str(sequence).upper()
    reverse = str(Seq(sequence).reverse_complement())
    forward = {sequence[i:i + K] for i in range(len(sequence) - K + 1)}
    backward = {reverse[i:i + K] for i in range(len(reverse) - K + 1)}
    return forward | backward


def similarity(left, right):
    return len(left & right) / max(1, min(len(left), len(right)))


with gzip.open(FASTQ, "rt") as handle:
    records = list(SeqIO.parse(handle, "fastq"))

# The dominant intact-molecule peak spans approximately 2.2--2.85 kb.
intact = [record for record in records if 2200 <= len(record.seq) <= 2850]
qualities = [float(np.mean(record.letter_annotations["phred_quality"])) for record in intact]
order = sorted(range(len(intact)), key=lambda i: qualities[i], reverse=True)
training = order[:min(240, len(order))]
sketches = {i: kmers(intact[i].seq) for i in range(len(intact))}

# Remove unrelated molecules/fragments before splitting the dominant plasmid family.
# A central high-quality medoid is found from a bounded training set; reads sharing
# less than 40% of its canonical k-mers are not part of the dominant plasmid peak.
central_candidates = training[:80]
central_sample = training[:160]
central = max(
    central_candidates,
    key=lambda i: np.median([similarity(sketches[i], sketches[j]) for j in central_sample]),
)
core = [i for i in range(len(intact)) if similarity(sketches[i], sketches[central]) >= 0.40]
training = sorted(core, key=lambda i: qualities[i], reverse=True)[:min(240, len(core))]

# Farthest-pair initialization within the dominant family, then k-medoids refinement.
best_pair = None
best_similarity = 2.0
for a_pos, left in enumerate(training):
    for right in training[a_pos + 1:]:
        value = similarity(sketches[left], sketches[right])
        if value < best_similarity:
            best_similarity = value
            best_pair = (left, right)

medoids = list(best_pair)
for _ in range(8):
    groups = [[], []]
    for index in core:
        scores = [similarity(sketches[index], sketches[medoid]) for medoid in medoids]
        groups[int(scores[1] > scores[0])].append(index)
    updated = []
    for group in groups:
        candidates = sorted(group, key=lambda i: qualities[i], reverse=True)[:80]
        sample = sorted(group, key=lambda i: qualities[i], reverse=True)[:160]
        updated.append(max(candidates, key=lambda i: np.median([similarity(sketches[i], sketches[j]) for j in sample])))
    if updated == medoids:
        break
    medoids = updated

groups = [[], []]
margins = []
for index in core:
    scores = [similarity(sketches[index], sketches[medoid]) for medoid in medoids]
    assignment = int(scores[1] > scores[0])
    groups[assignment].append(index)
    margins.append(abs(scores[0] - scores[1]))

with (OUT / "sequence_cluster_summary.tsv").open("w") as handle:
    handle.write("cluster\treads\tmedian_length\tmedian_qscore\tmedoid_length\tmedoid_qscore\twithin_medoid_similarity\n")
    for cluster, group in enumerate(groups, 1):
        medoid = medoids[cluster - 1]
        within = [similarity(sketches[i], sketches[medoid]) for i in group]
        handle.write(
            f"{cluster}\t{len(group)}\t{int(np.median([len(intact[i].seq) for i in group]))}"
            f"\t{np.median([qualities[i] for i in group]):.2f}\t{len(intact[medoid].seq)}"
            f"\t{qualities[medoid]:.2f}\t{np.median(within):.4f}\n"
        )
        SeqIO.write(intact[medoid], OUT / f"plasmid_species_{cluster}_representative.fastq", "fastq")
        representative = intact[medoid][:]
        representative.id = f"plasmid_species_{cluster}_representative"
        representative.description = f"high-quality medoid; cluster_reads={len(group)}"
        SeqIO.write(representative, OUT / f"plasmid_species_{cluster}_representative.fasta", "fasta")

with (OUT / "sequence_cluster_diagnostics.txt").open("w") as handle:
    handle.write(f"all_reads\t{len(records)}\n")
    handle.write(f"intact_peak_reads\t{len(intact)}\n")
    handle.write(f"dominant_family_reads\t{len(core)}\n")
    handle.write(f"excluded_unrelated_reads\t{len(intact) - len(core)}\n")
    handle.write(f"initial_farthest_pair_similarity\t{best_similarity:.4f}\n")
    handle.write(f"final_medoid_similarity\t{similarity(sketches[medoids[0]], sketches[medoids[1]]):.4f}\n")
    handle.write(f"median_assignment_margin\t{np.median(margins):.4f}\n")
    handle.write(f"fraction_margin_ge_0.05\t{np.mean(np.array(margins) >= 0.05):.4f}\n")

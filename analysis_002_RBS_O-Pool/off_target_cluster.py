#!/usr/bin/env python3
"""Find recurrent sequence families not explained by the dominant plasmid."""

import gzip
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq


ROOT = Path(__file__).resolve().parent
K = 13


def kmers(sequence):
    text = str(sequence).upper()
    reverse = str(Seq(text).reverse_complement())
    return {min(text[i:i + K], reverse[len(text) - i - K:len(text) - i]) for i in range(len(text) - K + 1)}


def similarity(left, right):
    return len(left & right) / max(1, min(len(left), len(right)))


with gzip.open(r"C:\Users\cholp\Downloads\002_RBS_O-Pool_reads.fastq.gz", "rt") as handle:
    records = list(SeqIO.parse(handle, "fastq"))
reference = SeqIO.read(ROOT / "plasmid_haplotype_2_representative.fasta", "fasta")
reference_kmers = kmers(reference.seq)
sets = [kmers(record.seq) for record in records]
containment = np.array([similarity(read, reference_kmers) for read in sets])
off = [i for i, value in enumerate(containment) if value < 0.30 and len(records[i].seq) >= 500]

# Connected components at high k-mer containment reveal recurrent off-target species.
parent = {i: i for i in off}


def find(value):
    while parent[value] != value:
        parent[value] = parent[parent[value]]
        value = parent[value]
    return value


for left_pos, left in enumerate(off):
    for right in off[left_pos + 1:]:
        if similarity(sets[left], sets[right]) >= 0.50:
            a, b = find(left), find(right)
            if a != b:
                parent[b] = a

components = {}
for index in off:
    components.setdefault(find(index), []).append(index)
groups = sorted(components.values(), key=len, reverse=True)

with (ROOT / "off_target_cluster_summary.tsv").open("w") as handle:
    handle.write("rank\treads\tmedian_length\tmin_length\tmax_length\tmedian_qscore\n")
    for rank, group in enumerate(groups[:20], 1):
        lengths = [len(records[i].seq) for i in group]
        qualities = [np.mean(records[i].letter_annotations["phred_quality"]) for i in group]
        handle.write(f"{rank}\t{len(group)}\t{int(np.median(lengths))}\t{min(lengths)}\t{max(lengths)}\t{np.median(qualities):.2f}\n")
        if len(group) >= 5:
            medoid = max(group, key=lambda i: np.median([similarity(sets[i], sets[j]) for j in group]))
            rep = records[medoid][:]
            rep.id = f"off_target_family_{rank}_representative"
            rep.description = f"cluster_reads={len(group)}"
            SeqIO.write(rep, ROOT / f"off_target_family_{rank}_representative.fasta", "fasta")

with (ROOT / "dominant_plasmid_containment.tsv").open("w") as handle:
    handle.write("metric\tvalue\n")
    for threshold in (0.30, 0.50, 0.70, 0.90):
        handle.write(f"reads_at_or_above_{threshold:.2f}\t{int(np.sum(containment >= threshold))}\n")
    handle.write(f"off_target_reads\t{len(off)}\n")
    handle.write(f"off_target_components\t{len(groups)}\n")


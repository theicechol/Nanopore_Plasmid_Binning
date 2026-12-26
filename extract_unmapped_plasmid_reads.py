#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path

import numpy as np
from Bio import SeqIO

from nanopore_plasmid_bin_assemble_polish import open_fastq, sequence_kmers


def extract_unmapped(input_fastq, reference_path, output_folder, k=15, minimum_fraction=0.20, minimum_hits=50):
    if k < 1 or minimum_hits < 0 or not 0 <= minimum_fraction <= 1:
        raise ValueError("Expected a positive k, a nonnegative hit count and a fraction between 0 and 1")
    for name in ("mapped.fastq", "unmapped.fastq", "mapping_audit.tsv", "summary.tsv"):
        destination = output_folder / name
        if destination.exists() and any(destination.samefile(path) for path in (input_fastq, reference_path)):
            raise ValueError(f"Output would overwrite an input file: {destination}")
    suffix = reference_path.suffix.lower()
    reference_format = "genbank" if suffix in {".gb", ".gbk", ".genbank"} else "fasta"
    reference_records = list(SeqIO.parse(reference_path, reference_format))
    if not reference_records:
        raise ValueError(f"No reference sequences found in {reference_path}")
    reference_kmers = set().union(*(sequence_kmers(record.seq, k) for record in reference_records))
    if not reference_kmers:
        raise ValueError(f"No usable {k}-mers found in {reference_path}")

    mapped, unmapped, audit_rows = [], [], []
    with open_fastq(input_fastq) as handle:
        for record in SeqIO.parse(handle, "fastq"):
            read_kmers = sequence_kmers(record.seq, k)
            hits = len(read_kmers & reference_kmers)
            fraction = hits / max(1, len(read_kmers))
            is_mapped = hits >= minimum_hits and fraction >= minimum_fraction
            (mapped if is_mapped else unmapped).append(record)
            audit_rows.append({
                "read_id": record.id,
                "length": len(record.seq),
                "mean_quality": f"{np.mean(record.letter_annotations['phred_quality']):.3f}",
                "reference_kmer_hits": hits,
                "read_kmers": len(read_kmers),
                "matched_fraction": f"{fraction:.6f}",
                "status": "mapped" if is_mapped else "unmapped",
            })

    if not audit_rows:
        raise ValueError("Input FASTQ contains no reads")
    output_folder.mkdir(parents=True, exist_ok=True)
    SeqIO.write(mapped, output_folder / "mapped.fastq", "fastq")
    SeqIO.write(unmapped, output_folder / "unmapped.fastq", "fastq")
    with open(output_folder / "mapping_audit.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=audit_rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(audit_rows)
    fractions = sorted(float(row["matched_fraction"]) for row in audit_rows)
    with open(output_folder / "summary.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerows([
            ("reference", reference_path.name),
            ("kmer_size", k),
            ("minimum_mapped_fraction", minimum_fraction),
            ("minimum_mapped_hits", minimum_hits),
            ("total_reads", len(audit_rows)),
            ("mapped_reads", len(mapped)),
            ("unmapped_reads", len(unmapped)),
            ("minimum_observed_fraction", f"{fractions[0]:.6f}"),
            ("median_observed_fraction", f"{np.median(fractions):.6f}"),
        ])
    return mapped, unmapped, audit_rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Extract reads lacking substantial sequence coverage against a plasmid reference")
    parser.add_argument("-i", "--input-fastq", required=True, type=Path)
    parser.add_argument("-r", "--reference", required=True, type=Path)
    parser.add_argument("-o", "--output-folder", required=True, type=Path)
    parser.add_argument("--kmer-size", type=int, default=15)
    parser.add_argument("--minimum-fraction", type=float, default=0.20)
    parser.add_argument("--minimum-hits", type=int, default=50)
    args = parser.parse_args()
    mapped_reads, unmapped_reads, _ = extract_unmapped(args.input_fastq, args.reference, args.output_folder, args.kmer_size, args.minimum_fraction, args.minimum_hits)
    print(f"mapped={len(mapped_reads)} unmapped={len(unmapped_reads)}")

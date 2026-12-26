#!/usr/bin/env python3
import argparse
import gzip
from pathlib import Path

from Bio import SeqIO

RC = str.maketrans("ACGT", "TGCA")


def kmers(sequence, k):
    sequence = str(sequence).upper()
    for i in range(len(sequence) - k + 1):
        kmer = sequence[i:i + k]
        yield min(kmer, kmer.translate(RC)[::-1])


def filter_reads(fastq, host, output, k=15, maximum_host_fraction=0.20):
    if k < 1 or not 0 <= maximum_host_fraction <= 1:
        raise ValueError("Expected a positive k and a host fraction between 0 and 1")
    if output.exists() and (output.samefile(fastq) or output.samefile(host)):
        raise ValueError(f"Output would overwrite an input file: {output}")
    # Each FASTA record ends at a contig boundary.
    host_kmers = set()
    for record in SeqIO.parse(host, "fasta"):
        host_kmers.update(kmers(record.seq, k))
    if not host_kmers:
        raise ValueError(f"No {k}-mers found in {host}")
    output.parent.mkdir(parents=True, exist_ok=True)
    retained = total = 0
    read_open = gzip.open if fastq.suffix == ".gz" else open
    write_open = gzip.open if output.suffix == ".gz" else open
    with read_open(fastq, "rt") as source, write_open(output, "wt") as target:
        for record in SeqIO.parse(source, "fastq"):
            total += 1
            read_kmers = set(kmers(record.seq, k))
            fraction = len(read_kmers & host_kmers) / max(1, len(read_kmers))
            if fraction <= maximum_host_fraction:
                SeqIO.write(record, target, "fastq")
                retained += 1
    return total, retained


def main():
    parser = argparse.ArgumentParser(description="Filter FASTQ reads by k-mer overlap with a host FASTA")
    parser.add_argument("fastq", type=Path)
    parser.add_argument("host", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--k", type=int, default=15)
    parser.add_argument("--maximum-host-fraction", type=float, default=0.20)
    args = parser.parse_args()
    total, retained = filter_reads(args.fastq, args.host, args.output, args.k, args.maximum_host_fraction)
    print({"total": total, "retained": retained})


if __name__ == "__main__":
    main()

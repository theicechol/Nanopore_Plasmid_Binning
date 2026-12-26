import gzip
import random
import tempfile
import unittest
from pathlib import Path

from Bio import SeqIO

from assemble_solid_path import assemble
from filter_host_reads import filter_reads
from polish_shared_target import polish


class ReadUtilityTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.folder = Path(directory.name)
        self.reads = self.folder / "reads.fastq"
        self.sequence = "".join(random.Random(419).choices("ACGT", k=120))

    def write_read(self, sequence):
        self.reads.write_text(f"@read\n{sequence}\n+\n{'I' * len(sequence)}\n")

    def test_closed_path_does_not_repeat_the_overlap(self):
        k = 15
        self.write_read(self.sequence + self.sequence[:k - 1])
        sequence, circular, *_ = assemble(self.reads, k, 1)
        self.assertTrue(circular)
        self.assertEqual(len(sequence), len(self.sequence))
        self.assertIn(sequence, self.sequence * 2)

    def test_linear_path_preserves_both_ends(self):
        self.write_read(self.sequence)
        sequence, circular, *_ = assemble(self.reads, 15, 1)
        self.assertFalse(circular)
        self.assertEqual(sequence, self.sequence)

    def test_coverage_follows_consensus_after_deletion(self):
        shortened = self.sequence[:60] + self.sequence[61:]
        self.write_read(shortened)
        consensus, _, (_, depth, agreement) = polish(self.sequence, [self.reads], iterations=1)
        self.assertEqual(consensus, shortened)
        self.assertEqual(depth, [1] * len(shortened))
        self.assertEqual(agreement, [1.0] * len(shortened))

    def test_no_support_does_not_report_seed_as_consensus(self):
        self.write_read("A" * 100)
        with self.assertRaisesRegex(ValueError, "No reads"):
            polish(self.sequence, [self.reads])

    def test_filter_does_not_join_host_records(self):
        host = self.folder / "host.fasta"
        host.write_text(">first\nAAAA\n>second\nCCCC\n")
        source = self.folder / "reads.fastq.gz"
        with gzip.open(source, "wt") as handle:
            handle.write("@across\nAACC\n+\nIIII\n@host\nTTTT\n+\nIIII\n")
        output = self.folder / "retained.fastq"
        self.assertEqual(filter_reads(source, host, output, k=4), (2, 1))
        self.assertEqual(SeqIO.read(output, "fastq").id, "across")

    def test_host_filter_protects_input(self):
        self.write_read(self.sequence)
        host = self.folder / "host.fasta"
        host.write_text(">host\nACGTACGTACGTACGT\n")
        with self.assertRaisesRegex(ValueError, "overwrite"):
            filter_reads(self.reads, host, self.reads)
        self.assertEqual(str(SeqIO.read(self.reads, "fastq").seq), self.sequence)

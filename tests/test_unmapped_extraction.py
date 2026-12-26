import csv
import tempfile
import unittest
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from extract_unmapped_plasmid_reads import extract_unmapped


class UnmappedExtractionTests(unittest.TestCase):
    def test_separates_matching_and_unrelated_reads(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            reference = SeqRecord(Seq("ACGTTGCA" * 40), id="reference", description="")
            matching = SeqRecord(reference.seq, id="matching", description="")
            unrelated = SeqRecord(Seq("TTAACCGG" * 40), id="unrelated", description="")
            for record in (matching, unrelated):
                record.letter_annotations["phred_quality"] = [40] * len(record.seq)
            SeqIO.write(reference, folder / "reference.fasta", "fasta")
            SeqIO.write([matching, unrelated], folder / "reads.fastq", "fastq")
            mapped, unmapped, _ = extract_unmapped(
                folder / "reads.fastq", folder / "reference.fasta", folder / "output",
                k=7, minimum_fraction=0.20, minimum_hits=2,
            )
            self.assertEqual([record.id for record in mapped], ["matching"])
            self.assertEqual([record.id for record in unmapped], ["unrelated"])
            with (folder / "output" / "mapping_audit.tsv").open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["status"] for row in rows], ["mapped", "unmapped"])
            with (folder / "output" / "summary.tsv").open(newline="") as handle:
                summary = dict(csv.reader(handle, delimiter="\t"))
            self.assertEqual(summary["total_reads"], "2")
            self.assertEqual(summary["mapped_reads"], "1")
            self.assertEqual(summary["unmapped_reads"], "1")

    def test_empty_input_preserves_previous_output(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            reads = folder / "reads.fastq"
            reads.touch()
            reference = folder / "reference.fasta"
            reference.write_text(">ref\nACGTACGTACGTACGT\n")
            previous = folder / "mapped.fastq"
            previous.write_text("previous run\n")
            with self.assertRaisesRegex(ValueError, "no reads"):
                extract_unmapped(reads, reference, folder)
            self.assertEqual(previous.read_text(), "previous run\n")

    def test_refuses_to_overwrite_input(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            reads = folder / "unmapped.fastq"
            reads.write_text("@read\nACGT\n+\nIIII\n")
            reference = folder / "reference.fasta"
            reference.write_text(">ref\nACGTACGTACGTACGT\n")
            with self.assertRaisesRegex(ValueError, "overwrite"):
                extract_unmapped(reads, reference, folder)


if __name__ == "__main__":
    unittest.main()

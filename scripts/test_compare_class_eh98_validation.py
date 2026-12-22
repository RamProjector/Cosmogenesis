"""Focused input-validation tests for the optional CLASS reference adapter."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_class_eh98 import read_csv


class CsvValidationTests(unittest.TestCase):
    def test_rejects_empty_table(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "empty.csv"
            path.write_text("a,b\n")
            with self.assertRaisesRegex(SystemExit, "no data rows"):
                read_csv(path)

    def test_rejects_missing_cell(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "short.csv"
            path.write_text("a,b\n1\n")
            with self.assertRaisesRegex(SystemExit, "missing fields"):
                read_csv(path)

    def test_accepts_well_formed_table(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "ok.csv"
            path.write_text("a,b\n1,2\n")
            self.assertEqual(read_csv(path), [{"a": "1", "b": "2"}])


if __name__ == "__main__":
    unittest.main()

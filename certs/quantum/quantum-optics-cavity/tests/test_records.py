"""Corpus completeness, wire format, independent acceptance and rounding tests."""

import io
import os
import subprocess
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from optics import drift, records

CHECKER = os.environ.get("OPTICS_CHECKER", str(ROOT / "build/check"))
DATA = (ROOT / "data/records.txt").read_bytes()


class RecordTests(unittest.TestCase):
    def test_exact_corpus(self):
        lines = [records.encode(k, x, records.outputs(k, x)) for k, x in records.cases()]
        self.assertEqual(len(lines), 303)
        self.assertEqual(len(set(lines)), len(lines))
        self.assertEqual(b"".join(lines), DATA)
        self.assertEqual(records.check(io.BytesIO(DATA), corpus=True), len(lines))
        self.assertEqual(records.check(io.BytesIO(DATA)), len(lines))

    def test_missing_duplicate_reordered(self):
        rows = DATA.splitlines(keepends=True)
        for lines in (rows[1:], rows[:-1], rows + rows[-1:], rows[::-1]):
            with self.assertRaises(ValueError):
                records.check(io.BytesIO(b"".join(lines)), corpus=True)

    def test_stream_errors(self):
        line = DATA.splitlines()[0]
        for bad in (b"", line, DATA[:-1], b"\n", b"x" * 1025 + b"\n", DATA + line + b" \n"):
            with self.assertRaises(ValueError):
                records.check(io.BytesIO(bad))
            run = subprocess.run([CHECKER], input=bad, capture_output=True, check=False)
            self.assertEqual(run.returncode, 1, run.stderr)
            self.assertIn(run.stderr.split(b" ")[0], (b"invalid", b"empty"))
            self.assertFalse(run.stdout)

    def test_number_grammar(self):
        for text in ("0", "123", "-5/3", "1/9223372036854775807", "-9223372036854775807"):
            self.assertEqual(records.rational(text), Q(text))
        for text in ("+1", "-0", "00", "1/1", "6/8", "1/0", "1/02", " 1", "1 ",
                     "1_1", "0.5", "١", "-9223372036854775808", "1/9223372036854775808"):
            with self.assertRaises(ValueError):
                records.rational(text)

    def test_additional_valid_inputs(self):
        # Fresh values near limits. A verifier matching canned examples will fail.
        rows = []
        for i in range(1, 17):
            for kind, inputs in (
                ("splitter", (Q(i, 16), Q(-15, i))),
                ("hom", (Q(i, 63), Q(63-i, 64))),
                ("cavity", (Q(i, 15), Q(-15, 16), Q(16, i))),
                ("jc", (Q(15, 16), 1024-i, Q(16, 15), Q(1, i), Q(i, 16))),
                ("airy", (Q(10000-i, 10000), Q(i, 9999))),
                ("fock", (1024-i, 1023-i)),
                ("squeeze", (Q(16, i),)),
            ):
                row = records.encode(kind, inputs, records.outputs(kind, inputs))
                self.assertEqual(records.verify(row)[:2], (kind, inputs))
                rows.append(row)
        run = subprocess.run([CHECKER], input=b"".join(rows), capture_output=True, check=True)
        self.assertEqual(run.stdout, b"native verified 112 records\n")

    def test_ties_and_sign(self):
        for bits in (8, 24):
            for e in (-4, 0, 3):
                x = Q(2)**e
                step = x / 2**(bits - 1)
                for sign in (-1, 1):
                    self.assertEqual(drift.rounded(sign * (x + step/2), bits), sign*x)
                    self.assertEqual(drift.rounded(sign * (x + 3*step/2), bits), sign*(x+2*step))
                    self.assertEqual(drift.rounded(sign * (x - step/2), bits), sign*(x-step/2))
            self.assertEqual(drift.rounded(Q(0), bits), 0)

    def test_physical_reversal(self):
        cases = list(drift.cases())
        self.assertEqual(len(cases), 8)
        for kind, inputs in cases:
            _, R, c1, c2 = inputs
            F, tr, det, a, b, c, d, rounded, stored, residual = drift.compute(kind, *inputs)
            self.assertEqual(F, records.outputs("airy", (R, 0))[0])
            self.assertEqual((tr, det), (4*(1-c1)*(1-c2)-2, 1))
            self.assertLess(abs(tr), 2)
            self.assertGreater(rounded, 2)
            self.assertEqual(stored, a*d - b*c)
            self.assertNotEqual(stored, 1)
            self.assertEqual(residual, (1-a)*(1-d) - b*c)
            self.assertLess(residual, 0)
            # The oriented area of the basis after two applications is det².
            self.assertEqual((a*a+b*c)*(d*d+b*c) - b*c*(a+d)**2, stored**2)
        values = [drift.compute(k, *x) for k, x in cases[:2]]
        self.assertEqual(values[0][-2], Q(4398041245791, 4398046511104))
        self.assertEqual(values[1][-2], Q(457, 512))

    def test_reject_false_witness(self):
        for row in ((24, Q(9999,10000), 2, 2), (8, Q(99,100), Q(3,2), Q(3,2)),
                    (10, 1, 2, 2), (8, 0, 2, 2), (24.0, Q(99,100), 2, 2)):
            with self.assertRaises(ValueError):
                drift.compute("drift", *row)


if __name__ == "__main__":
    unittest.main()

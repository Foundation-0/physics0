"""Replay raw string fields through the independent C balance checker."""

from fractions import Fraction
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import certify
from thermocert.native import Relations


class RelationsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.relations = Relations()
        raw = (ROOT / "data" / "certificates.jsonl").read_bytes().splitlines()
        cls.rows = list(map(json.loads, raw))

    def test_c_baseline(self):
        for i, row in enumerate(self.rows, 1):
            with self.subTest(line=i, kind=row["kind"]):
                self.assertTrue(self.relations.accepts(row))

    def test_exact_near_boundary(self):
        # Use inputs outside the fixture grid and stress carries across limbs.
        for exponent in (17, 29, 41, 57):
            for sign in (-1, 0, 1):
                tiny = Fraction(sign, 10**exponent)
                ledger = dict(qh=Fraction(2), work=1 - tiny, qc=1 + tiny,
                              tc=Fraction(150), th=Fraction(300), t0=Fraction(250))
                tensor = dict(l11=Fraction(5), l12=Fraction(-3), l21=Fraction(-3),
                              l22=(9 + tiny) / 5, x1=Fraction(3), x2=Fraction(5))
                fluid = dict(t=1 + tiny, v=Fraction(1), cv=Fraction(4))
                for kind, inputs in (("engine", ledger), ("onsager", tensor),
                                     ("van_der_waals", fluid)):
                    row = certify.record(kind, inputs)
                    with self.subTest(kind=kind, exponent=exponent, sign=sign):
                        self.assertTrue(self.relations.accepts(row))

    def test_arithmetic_capacity(self):
        # Inputs fit the wire limit, but the derived determinant needs 161 digits.
        x = Fraction(10**80)
        row = certify.record("onsager", dict(l11=x, l22=x, l12=Fraction(0),
                                              l21=Fraction(0), x1=Fraction(1), x2=Fraction(1)))
        raw = certify.encode(row)
        self.assertEqual(certify.verify_line(raw), "positive_definite")
        with self.assertRaisesRegex(ValueError, "capacity"):
            certify.verify_line(raw, self.relations)

    def test_c_forged_claims(self):
        survivors = set()
        for row in self.rows:
            certificate = row["certificate"]
            for name, value in certificate.items():
                if name == "status":
                    changed = "reversible" if value != "reversible" else "irreversible"
                elif name == "reciprocal":
                    changed = "no" if value == "yes" else "yes"
                else:
                    changed = str(Fraction(value) + Fraction(1, 10**20))
                altered = {**row, "certificate": {**certificate, name: changed}}
                if self.relations.accepts(altered):
                    survivors.add((row["kind"], name))
        self.assertEqual(survivors, set())


if __name__ == "__main__":
    unittest.main()

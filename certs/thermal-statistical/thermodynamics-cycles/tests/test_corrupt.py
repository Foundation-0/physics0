"""Unique adversarial wire records, including well-formed semantic forgeries."""

from fractions import Fraction
from io import BytesIO
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import certify


def corruptions(lines):
    for raw in lines:
        obj = json.loads(raw)
        claim = obj["certificate"]
        for name, value in claim.items():
            if name == "status":
                wrong = "reversible" if value != "reversible" else "irreversible"
            elif name == "reciprocal":
                wrong = "no" if value == "yes" else "yes"
            else:
                wrong = str(Fraction(value) + Fraction(1, 10**20))
            forged = {**claim, name: wrong}
            yield "claim", certify.encode({**obj, "certificate": forged})
        for key in obj["inputs"]:
            fields = obj["inputs"].copy()
            del fields[key]
            yield "missing", certify.encode({**obj, "inputs": fields})
        yield "extra", certify.encode({**obj, "certificate": {**claim, "unused": "0"}})
        yield "duplicate", b'{"kind":"unknown",' + raw[1:]
        yield "framing", raw.rstrip(b"\n")
        yield "schema", certify.encode({**obj, "kind": [obj["kind"]]})

    example = json.loads(lines[0])
    for v in (True, False, 600, 600.0, None, [], {}, "", "-0", "+600", "0600",
              "600/1", "1200/2", "600/-1", "600/0", "600.0", "6e2", " 600", "600 ",
              "6_00", "∞", "٦٠٠", "1" * 129, "1/" + "2" * 129, "0", "-600", "300"):
        yield "input", certify.encode({**example, "inputs": {**example["inputs"], "th": v}})
    for raw in (b"", b"\n", b"{}\n", b"null\n", b"NaN\n", b"\xff\n", lines[0] * 2,
                b"[" * 2000 + b"]" * 2000, b"0" * (certify.MAX_LINE + 1),
                lines[0].replace(b'"th":"600"', b'"th":Infinity'),
                lines[0].replace(b'"eta":"1/2"', b'"eta":0.5'),
                lines[0].replace(b'"delta_u":"0"', b'"delta_u":false')):
        yield "wire", raw


class Adversarial(unittest.TestCase):
    def test_unique_corruptions(self):
        lines = certify.CORPUS.read_bytes().splitlines(keepends=True)
        valid = set(lines)
        self.assertEqual(len(valid), len(lines))
        for raw in lines:
            certify.verify_line(raw)
        seen, counts = set(), {}
        for category, raw in corruptions(lines):
            if raw in seen:
                continue
            seen.add(raw)
            self.assertNotIn(raw, valid)
            with self.assertRaises(ValueError, msg=f"{category} accepted: {raw[:240]!r}"):
                certify.verify_line(raw)
            counts[category] = counts.get(category, 0) + 1
        self.assertGreaterEqual(counts["claim"], 500)
        print(f"Unique corruptions rejected: {len(seen)} {counts}")

    def test_reference_order_and_completeness(self):
        lines = certify.CORPUS.read_bytes().splitlines(keepends=True)
        for broken in ([], lines[1:], lines[:-1], lines[::-1], lines + lines[:1]):
            with self.assertRaises(ValueError):
                certify.verify(BytesIO(b"".join(broken)), pinned=True)
        counts = certify.verify(BytesIO(b"".join(lines)), pinned=True)
        self.assertEqual(sum(counts.values()), 100)
        self.assertEqual(counts["obstruction"], 5)

    def test_custom_ledger_and_forged_labels(self):
        inputs = dict(qh=Fraction(20), qc=Fraction(5), work=Fraction(15),
                      th=Fraction(500), tc=Fraction(250), t0=Fraction(240))
        obj = certify.record("engine", inputs)
        self.assertEqual(certify.verify(BytesIO(certify.encode(obj))), {"obstruction": 1})
        obj["certificate"]["status"] = "irreversible"
        with self.assertRaises(ValueError):
            certify.verify_line(certify.encode(obj))
        obj["inputs"]["work"] = "14"
        with self.assertRaisesRegex(ValueError, "first law"):
            certify.verify_line(certify.encode(obj))


if __name__ == "__main__":
    unittest.main()

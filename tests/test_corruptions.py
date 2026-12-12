"""Require both verifiers to reject every single adversarial record."""

import os
import subprocess
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from optics import records

CHECKER = os.environ.get("OPTICS_CHECKER", str(ROOT / "build/check"))
GOOD = (ROOT / "data/records.txt").read_bytes().splitlines(keepends=True)


def altered_fields():
    for line in GOOD:
        family, inputs, results = records.verify(line)
        for i, value in enumerate(results):
            # Keep valid syntax, including for flags and values at zero.
            change = 1 - value if value in (0, 1) else -value
            yield records.encode(family, inputs, results[:i] + (change,) + results[i+1:])


def malformed():
    for line in GOOD:
        yield b"!" + line
        yield line.replace(b" ", b"  ", 1)
        yield line.replace(b" ", b"\t", 1)
        yield line[:-1] + b"\x00\n"
        yield line[:-1] + b"\r\n"
        yield line[:-1] + b" 0\n"
        yield line.rsplit(b" ", 1)[0] + b"\n"
    for kind in records.SCHEMA:
        line = next(row for row in GOOD if row.startswith(kind.encode() + b" "))
        tag, _, suffix = line.split(b" ", 2)
        for token in (b"-0", b"+1", b"01", b".5", b"1e0", b"1_0", b"1/0",
                      b"0/2", b"2/2", b"1/1", b"1/02", b"1/-2", b"1/2/3",
                      b"NaN", b"inf", b"\xff", b"9223372036854775808",
                      b"-9223372036854775808", b"1/9223372036854775808",
                      b"1" * 1100):
            yield tag + b" " + token + b" " + suffix
    yield b"\n"
    yield b"hom" + b" 1" * 64 + b"\n"


def forge(family, inputs, **edits):
    result = dict(zip(records.SCHEMA[family][1], records.outputs(family, inputs)))
    if not edits.keys() <= result.keys():
        raise KeyError("unknown certificate field")
    result.update(edits)
    return records.encode(family, inputs, result.values())


def forgeries():
    # Multi-field claims designed to pass weaker checks such as normalization.
    half = Q(1, 2)
    yield forge("hom", (half, 0), p20=half, p11=0, p02=half)
    yield forge("hom", (half, 1), p20=Q(1, 4), p11=half, p02=Q(1, 4))
    yield forge("splitter", (half, 1), p0=1, p1=0)
    yield forge("splitter", (half, 1), r=Q(4, 5), t=Q(3, 5))
    yield forge("fock", (7, 7), aa_dag=8, commutator=1, defect=0)
    yield forge("cavity", (1, 3, 3), stable=1, growth=1)
    yield forge("cavity", (1, 0, 0), C=1, det=-1)
    yield forge("cavity", (1, 0, 0), A=0, D=2, det=0)
    yield forge("squeeze", (1,), xvar=Q(1, 8), pvar=Q(1, 8), det=Q(1, 64))
    yield forge("squeeze", (1,), xp=Q(1, 8), det=Q(3, 64))
    yield forge("jc", (1, 3, 3, 5, 1), gap=1, strong=1)
    yield forge("airy", (half, 0), lo=half, hi=half)
    yield forge("drift", (8, Q(9999,10000), Q(9227,4000), Q(8851,5014)),
                stored_det=1, poly_at_one=0)


class Corruptions(unittest.TestCase):
    def test_rejection(self):
        groups = [list(stream()) for stream in (altered_fields, malformed, forgeries)]
        bad = [line for group in groups for line in group]
        self.assertEqual(len(set(bad)), len(bad))
        self.assertGreaterEqual(len(bad), 500)
        for line in bad:
            with self.assertRaises(ValueError, msg=repr(line)):
                records.verify(line)

        # Bracket each group with good controls. A crash, truncated output or
        # a parser that simply rejects all inputs cannot pass this check.
        payload = bytearray()
        expected = bytearray()
        for group in groups:
            payload.extend(b"".join(GOOD + group))
            expected.extend(b"1\n" * len(GOOD) + b"0\n" * len(group))
        payload.extend(GOOD[0])
        expected.extend(b"1\n")
        run = subprocess.run([CHECKER, "--batch"], input=payload, stdout=subprocess.PIPE, check=True)
        self.assertEqual(run.stdout, expected)
        fields, grammar, collusion = map(len, groups)
        print(f"corruptions rejected by both={len(bad)}/{len(bad)} "
              f"fields={fields} malformed={grammar} multi-field={collusion}")


if __name__ == "__main__":
    unittest.main()

"""Cross-check both wire verifiers on valid data and distinct corrupt records."""

from fractions import Fraction as Q
from io import BytesIO
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]
from native import binary
import certificates as wire
import shock


def native(data, *args):
    return subprocess.run([binary("verify"), *args], input=data, stdout=subprocess.PIPE,
                          check=False, timeout=30, stderr=subprocess.PIPE)


def altered_fields():
    # Change every numerical claim in turn, keeping the encoding canonical.
    for row in shock.rows():
        for i, x in enumerate(row[1:], 1):
            changed = Q(x.numerator + 1, x.denominator)
            yield wire.encode(row[:i] + (changed,) + row[i+1:])


def hostile_records():
    for g in shock.GASES:
        row = shock.shock(g, 3, -1, Q(3, 4))
        cap = (g + 1) / (g - 1)
        for density in (cap, cap + 1, Q(0), Q(-1)):
            yield wire.encode(row[:5] + (density,) + row[6:])
        yield wire.encode(("X",) + row[1:])
    yield wire.encode(("S",) + shock.expansion()[1:])

    row = shock.shock(Q(7, 5), 3, -1, Q(3, 4))
    for i in range(1, len(row)):
        for x in (Q(wire.LIMIT), Q(-wire.LIMIT), Q(1, wire.LIMIT),
                  Q(wire.LIMIT, wire.LIMIT - 1)):
            yield wire.encode(row[:i] + (x,) + row[i+1:])
    # Lexical violations, including equivalent numbers in noncanonical form.
    line = wire.encode(shock.isentropic(2, 1))[:-1]
    for field in (b"", b"1", b"+1/1", b"01/1", b"1/01", b"1/-1", b"1/+1", b"-0/1",
                  b"1/0", b"0/0", b"2/2", b"1.0", b"1e0", b"1_0/10", b"1/1/1",
                  b"9223372036854775808/1", b"-9223372036854775808/1",
                  b"1/9223372036854775808", b"9" * 4096, b"\xff/1", b"1/1\x00"):
        yield line.replace(b"1/1", field, 1) + b"\n"
    for damaged in (b"", b"I", line + b" 1/1", line[1:], line[:-1], line + b" ",
                    line + b"\r", b" " + line, line.replace(b" ", b"\t"),
                    line.replace(b" ", b"  "), line.lower(), b"Z" + line[1:]):
        yield damaged + b"\n"


class WireTests(unittest.TestCase):
    def test_grid_and_replay(self):
        data = wire.CORPUS.read_bytes()
        self.assertEqual(data, b"".join(map(wire.encode, shock.rows())))
        self.assertEqual(wire.check(BytesIO(data), corpus=True), {"S": 396, "X": 1, "I": 51})
        proc = native(data)
        self.assertEqual((proc.returncode, proc.stdout, proc.stderr), (0, b"448\n", b""))

    def test_off_grid(self):
        # The entropy comparison here needs substantially more than 128 bits.
        cases = [shock.shock(Q(7, 5), 1 + Q(1, 2**14))]
        for g in shock.GASES:
            for d in (-17, Q(-1, 6), 0, 20):
                for q in (0, Q(5, 12), 8):
                    cases.append(shock.shock(g, Q(19, 7), d, q))
        cases.extend(shock.isentropic(g, Q(7, 9)) for g in shock.AREA_POWERS)
        data = b"".join(map(wire.encode, cases))
        self.assertEqual(sum(wire.check(BytesIO(data)).values()), len(cases))
        proc = native(data, "--batch")
        self.assertEqual((proc.returncode, proc.stdout, proc.stderr),
                         (0, b"1\n" * len(cases), b""))

    def test_corruptions(self):
        semantic = list(altered_fields())
        bad = semantic + list(hostile_records())
        self.assertEqual(len(semantic), 5365)
        self.assertEqual(len(set(bad)), len(bad))
        for line in bad:
            with self.assertRaises(ValueError, msg=repr(line[:150])):
                wire.check(BytesIO(line))
        # Include valid sentinels on both sides to check parser recovery.
        valid = wire.encode(shock.expansion())
        proc = native(valid + b"".join(bad) + valid, "--batch")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stderr, b"")
        self.assertEqual(proc.stdout, b"1\n" + b"0\n" * len(bad) + b"1\n")
        print(f"Both verifiers rejected {len(bad)}/{len(bad)} distinct corrupt records")

    def test_stream_failures(self):
        valid = wire.encode(shock.expansion())
        for data in (b"", valid[:-1], valid + b"\n", valid + b"X\n" + valid):
            with self.assertRaises(ValueError):
                wire.check(BytesIO(data))
            result = native(data)
            self.assertEqual((result.returncode, result.stdout), (1, b""))
        self.assertEqual(native(valid, "--unknown").returncode, 2)

    def test_grid_completeness(self):
        data = wire.CORPUS.read_bytes()
        a, b, rest = data.split(b"\n", 2)
        for changed in (data[:-len(data.splitlines(keepends=True)[-1])],
                        data + data, a + b"\n" + data, b"\n".join((b, a, rest))):
            with self.assertRaises(ValueError):
                wire.check(BytesIO(changed), corpus=True)

    def test_encode_rejects_lossy_data(self):
        row = shock.expansion()
        for x in (True, 0.5, "1/2", 2**63, -(2**63), Q(1, 2**63)):
            with self.assertRaises(ValueError):
                wire.encode(row[:2] + (x,) + row[3:])


if __name__ == "__main__":
    unittest.main()

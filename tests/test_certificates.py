"""Replay framing, limits and mathematical tampering."""

from collections import Counter
from io import BytesIO
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import certificates as cert


class CertificateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = cert.DATA.read_bytes()
        cls.rows = cls.data.splitlines(keepends=True)

    def test_corpus(self):
        self.assertEqual(cert.verify_stream(BytesIO(self.data)), Counter(vortex=26, mac=6, flow=18))
        self.assertEqual(self.data, b"".join(map(cert.encode, cert.records())))
        self.assertEqual(len(set(self.rows)), 50)

    def test_stream_order(self):
        for split in (self.rows[:-1], self.rows[1:], self.rows[::-1],
                      self.rows + self.rows[:1], [self.rows[0]] + self.rows, self.rows + [b"\n"]):
            with self.assertRaises(cert.Rejected):
                cert.verify_stream(BytesIO(b"".join(split)))

    def test_encoding(self):
        first = self.rows[0]
        for raw in (first.replace(b"-15/8", b"-30/16"), first.replace(b"-15/8", b"1/0"),
                    first.replace(b"false", b"0"), first.replace(b"false", b"0.0"),
                    first.replace(b'":0', b'":false'), first.rstrip(), first + b"\n",
                    first.replace(b'{', b'{"kind":"vortex",', 1), first + b"\xff",
                    b"["*1500 + b"]"*1500, b"9"*500, b"0"*65537, b"null", b"{}", b""):
            with self.assertRaises(cert.Rejected):
                cert.verify_line(raw)

    def test_stale_result(self):
        for kind in ("vortex", "mac", "flow"):
            record = next(json.loads(row) for row in self.rows if json.loads(row)["kind"] == kind)
            if kind == "vortex":
                record["input"]["vortices"][2][2] = -7
            elif kind == "mac":
                record["input"]["u"][0] += 1
            else:
                record["input"]["speed"] = 3
            with self.assertRaisesRegex(cert.Rejected, "canonical replay"):
                cert.verify_line(cert.encode(record))

    def test_input_limits(self):
        for kind, change in (("vortex", {"n": 10**10}), ("mac", {"nx": 10**10}),
                             ("flow", {"coefficients": [1]*200})):
            record = next(json.loads(row) for row in self.rows if json.loads(row)["kind"] == kind)
            record["input"].update(change)
            with self.assertRaisesRegex(cert.Rejected, "limits"):
                cert.verify_line(cert.encode(record))

    def test_plausible_false_results(self):
        changes = [
            ("collapse_time", "8584/106"), ("motion", "expansion"),
            ("stability", "unstable"), ("angular", 0), ("inner_products", [0,1,0]),
            ("circulation_over_2pi", 2), ("wall_shear", 0), ("sign_changes", 2),
        ]
        for field, wrong in changes:
            record = next(json.loads(row) for row in self.rows if field in json.loads(row)["result"])
            self.assertNotEqual(record["result"][field], wrong)
            record["result"][field] = wrong
            with self.assertRaises(cert.Rejected):
                cert.verify_line(cert.encode(record))


if __name__ == "__main__":
    unittest.main()

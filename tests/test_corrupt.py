"""Corrupt the full stream, including one targeted edit of every field."""

import hashlib
import io
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import certify


def edit(value):
    if type(value) is int:
        return value ^ 1
    if value.startswith("0x"):
        return (float.fromhex(value) + 1).hex()
    if len(value) == 64 and all(c in "0123456789abcdef" for c in value):
        return f"{int(value, 16) ^ 1:064x}"
    first, sep, rest = value.partition(",")
    try:
        return str(Q(first) + 1) + sep + rest
    except ValueError:
        return value + "-altered"


def corruptions(rows):
    lines = list(map(certify.encode, rows))
    full = b"".join(lines)
    for i, row in enumerate(rows):
        for key, value in row.items():
            bad = dict(row, **{key: edit(value)})
            yield f"{row['id']}.{key}", b"".join([*lines[:i], certify.encode(bad), *lines[i+1:]])
    first, second = lines[:2]
    rest = b"".join(lines[1:])
    for name, stream in (
        ("empty", b""),
        ("duplicate key", b'{"kind":"yee",' + full[1:]),
        ("unknown field", b'{"padding":0,' + full[1:]),
        ("missing field", certify.encode({k: v for k, v in rows[0].items() if k != "id"}) + rest),
        ("extra line", full + first),
        ("duplicate line", first + full),
        ("missing first", rest),
        ("missing last", full[:-len(lines[-1])]),
        ("permutation", second + first + b"".join(lines[2:])),
        ("missing newline", full[:-1]),
        ("extra newline", full + b"\n"),
        ("truncated", full[:len(full)//2]),
        ("binary", full + b"\x00"),
        ("invalid encoding", b"\xff" + full),
        ("blank", b" " + full),
        ("nonfinite", b'{"steps":NaN}\n' + rest),
        ("type", first.replace(b'"steps":6', b'"steps":6.0') + rest),
        ("boolean", first.replace(b'"steps":6', b'"steps":true') + rest),
        ("fraction alias", first.replace(b'"div_initial":"0"', b'"div_initial":"0/1"') + rest),
        ("oversize", b"9"*65536 + rest),
    ):
        yield name, stream


class CorruptTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = certify.generate()

    def test_checked_in_corpus(self):
        with certify.DATA.open("rb") as stream:
            certify.verify(stream, self.rows)

    def test_corrupted_streams(self):
        seen = set()
        rejected = 0
        for name, data in corruptions(self.rows):
            with self.subTest(edit=name):
                digest = hashlib.sha256(data).digest()
                self.assertNotIn(digest, seen)
                seen.add(digest)
                with self.assertRaises(ValueError):
                    certify.verify(io.BytesIO(data), self.rows)
                rejected += 1
        self.assertEqual(rejected, 906)
        print(f"corrupt records and streams rejected {len(seen)}/{len(seen)}")


if __name__ == "__main__":
    unittest.main()

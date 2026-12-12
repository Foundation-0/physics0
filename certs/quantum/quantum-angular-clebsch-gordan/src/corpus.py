"""Canonical byte encoding and integrity checks for the public certificate set."""

from fractions import Fraction
from hashlib import sha256
import json


def _fraction(value):
    if isinstance(value, Fraction):
        return [value.numerator, value.denominator]
    raise TypeError(f"unexpected field of type {type(value)}")


class Corpus:
    def __init__(self):
        self.files = {}
        self.jobs = bytearray()
        self.wide = bytearray()

    def record(self, stem, obj):
        row = json.dumps(obj, default=_fraction, sort_keys=True, separators=(",", ":"),
                         allow_nan=False)
        self.files.setdefault(stem + ".jsonl", bytearray()).extend((row + "\n").encode("ascii"))

    def emit(self, *words):
        self.jobs.extend((" ".join(map(str, words)) + "\n").encode("ascii"))
        # A positive odd dilation preserves triangle, projection and parity.
        # For dots, scale only one factor per term and the common target.
        scale = 2**40 + 1
        wide = list(words)
        if not words[0]:
            wide[1:7] = [x*scale for x in words[1:7]]
            if max(map(abs, wide[1:7])) > 2**60:
                raise ArithmeticError("wide label out of bounds")
        else:
            wide[2] *= scale
            for i in range(words[1]):
                offset = 0 if words[0] == 1 else i % 2
                wide[3 + 2*i + offset] *= scale
            terms = [x*y for x, y in zip(wide[3::2], wide[4::2])]
            if (max(map(abs, wide[2:])) >= 2**63 or sum(map(abs, terms)) >= 2**63
                    or sum(terms) != wide[2]):
                raise ArithmeticError("invalid wide integer job")
        self.wide.extend((" ".join(map(str, wide)) + "\n").encode("ascii"))

    def finish(self):
        self.files["SHA256SUMS"] = "".join(
            f"{sha256(data).hexdigest()}  {name}\n" for name, data in sorted(self.files.items())
        ).encode("ascii")

    def compare(self, files):
        if files.keys() != self.files.keys():
            raise ValueError("certificate file set mismatch")
        for name, reference in self.files.items():
            if files[name] != reference:
                raise ValueError(f"regeneration mismatch in {name}")

    def check(self, directory):
        self.compare({p.name: p.read_bytes() for p in directory.iterdir()})

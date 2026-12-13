"""Verify all published records and run independent algebra and mutation checks."""

from hashlib import sha256
from itertools import chain
import json
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
FILES = ("angular", "binary32", "kepler_a", "kepler_b", "rydberg", "shells")


def proof(module):
    # Anchor each file explicitly. Isolated mode leaves the working directory
    # off the import path. The verifier never loads the producer.
    return runpy.run_path(str(ROOT / (module + ".py")))


def check_hashes(directory):
    files = [name + ".jsonl" for name in FILES]
    if {p.name for p in directory.iterdir()} != {*files, "SHA256SUMS"}:
        raise ValueError("unexpected dataset inventory")
    expected = []
    for name in files:
        digest = sha256((directory / name).read_bytes()).hexdigest()
        expected.append(f"{digest}  {name}\n")
    if (directory / "SHA256SUMS").read_bytes() != "".join(expected).encode("ascii"):
        raise ValueError("invalid manifest")


def decode(line):
    row = json.loads(line)
    # Reject duplicate keys, CRLF, alternative numeric tokens and hidden bytes.
    if (type(row) is not dict or
            line != (json.dumps(row, separators=(",", ":"), sort_keys=True) + "\n").encode("ascii")):
        raise ValueError("noncanonical JSONL")
    return row


def rows(name):
    with (ROOT / "data" / (name + ".jsonl")).open("rb") as stream:
        for i, line in enumerate(stream, 1):
            try:
                yield decode(line)
            except ValueError as exc:
                raise ValueError(f"{name} line {i}: {exc}") from exc


def reject(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise ValueError(f"escaped corruption in {function.__name__}")


def storage_tests():
    for malformed in (b'{"n":1,"n":1}\n', b'{"n":1}\r\n', b'{"n":1}', b'[]\n'):
        reject(decode, malformed)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for path in (ROOT / "data").iterdir():
            (folder / path.name).write_bytes(path.read_bytes())
        check_hashes(folder)
        manifest = folder / "SHA256SUMS"
        valid = manifest.read_bytes()
        manifest.write_bytes(valid[:-1])
        reject(check_hashes, folder)
        manifest.write_bytes(valid)
        target = folder / "shells.jsonl"
        target.write_bytes(target.read_bytes().replace(b'"capacity":2,', b'"capacity":3,'))
        reject(check_hashes, folder)
        target.unlink()
        reject(check_hashes, folder)
    return 7


def field_tests(check, name):
    # Bypass hashing. A recomputed manifest must not mask changed fields,
    # missing rows, repeated rows, extra fields or wrong primitive types.
    table = list(rows(name))
    first = table[0]
    for key, value in first.items():
        if type(value) is int:
            bad = value + 1
        elif type(value) is list:
            bad = value + ["0"]
        else:
            bad = value + "0"
        reject(check, chain([{**first, key: bad}], table[1:]))
    key = next(k for k, v in first.items() if type(v) is int)
    reject(check, chain([{**first, key: str(first[key])}], table[1:]))
    reject(check, chain([{**first, "extra": 0}], table[1:]))
    reject(check, chain([first], table))
    reject(check, table[:-1])
    reject(check, chain(table, [first]))
    return len(first) + 5


def main():
    check_hashes(ROOT / "data")
    spectra, shells = proof("spectra"), proof("shells")
    reports = {
        "classical": proof("classical")["verify"](chain(rows("kepler_a"), rows("kepler_b"))),
        "operators": proof("operators")["verify"](),
        "pauli": proof("pauli")["verify"](),
        "shells": shells["verify"](rows("shells")),
        "spectra": spectra["verify"](rows("rydberg"), rows("angular"), rows("binary32")),
    }
    faults = storage_tests()
    for name, check in (("angular", spectra["check_dipoles"]),
                        ("binary32", spectra["check_radio"]),
                        ("rydberg", spectra["check_lines"]),
                        ("shells", shells["verify"])):
        faults += field_tests(check, name)
    reports["integrity"] = dict(files=len(FILES), mutations=faults)
    for name, report in reports.items():
        print(name, json.dumps(report, sort_keys=True))
    print("Python PASS", "mutations_rejected=" + str(sum(d["mutations"] for d in reports.values())))


if __name__ == "__main__":
    main()

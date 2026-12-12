"""Bind source and data to a single, reproducible SHA-256 manifest."""

import argparse
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def manifest():
    # Deliberately exclude the manifest itself and local build products.
    files = [ROOT / f for f in (".gitattributes", ".gitignore", "LICENSE", "Makefile", "README.md", "PROOFS.md")]
    for pattern in ("*.py", "data/*", "native/*"):
        files.extend(ROOT.glob(pattern))
    lines = []
    for path in sorted(files):
        if not path.is_file() or path.is_symlink():
            raise ValueError(f"not a regular file: {path.name}")
        digest = sha256(path.read_bytes()).hexdigest()
        lines.append(f"{digest}  {path.relative_to(ROOT).as_posix()}\n")
    return "".join(lines).encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seal", action="store_true", help="rewrite SHA256SUMS")
    args = parser.parse_args()
    output = ROOT / "SHA256SUMS"
    expected = manifest()
    if args.seal:
        output.write_bytes(expected)
    if output.read_bytes() != expected:
        raise SystemExit("SHA256SUMS mismatch")
    print(f"SHA256SUMS PASS files={len(expected.splitlines())}")


if __name__ == "__main__":
    main()

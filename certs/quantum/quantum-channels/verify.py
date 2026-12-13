"""Replay the exact certificates or deterministically regenerate both data files."""

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from qcert.exact import require
from qcert.records import canonical, channel_stream, evidence, verify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the reference files")
    parser.add_argument("--data", type=Path, default=ROOT / "data", help="corpus directory")
    args = parser.parse_args()
    corpus = args.data / "certificates.jsonl"
    native = args.data / "channels.txt"
    records = list(evidence())
    projection = channel_stream(records)
    if args.write:
        args.data.mkdir(parents=True, exist_ok=True)
        corpus.write_bytes(b"".join(canonical(*pair) for pair in records))
        native.write_bytes(projection)
    with corpus.open("rb") as stream:
        count = verify(stream, records)
    with native.open("rb") as stream:
        require(stream.read(len(projection)+1) == projection, "C projection mismatch")
    channels = [p for name, p in records if name.startswith("channel/")]
    units = sum(ch["basis_checks"] for ch in channels)
    print(f"verified {count} records, {len(channels)} channels, {units} matrix units")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        sys.exit(str(error))

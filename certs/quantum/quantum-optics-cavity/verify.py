"""Verify the distributed corpus or a stream of standalone certificates."""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from optics import records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--emit", action="store_true", help="write the canonical corpus to stdout")
    group.add_argument("--stream", action="store_true", help="verify records from stdin in any order")
    args = parser.parse_args()
    if args.emit:
        for family, inputs in records.cases():
            sys.stdout.buffer.write(records.encode(family, inputs, records.outputs(family, inputs)))
        return
    if args.stream:
        count = records.check(sys.stdin.buffer)
    else:
        with (ROOT / "data/records.txt").open("rb") as stream:
            count = records.check(stream, corpus=True)
    print(f"rational oracle verified {count} records")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        sys.exit(str(error))

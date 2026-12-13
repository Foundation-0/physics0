"""Rebuild every artefact in memory. Only --write changes the checkout."""

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from proof import boundary, local, quantum, storage


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    write = parser.parse_args().write
    modules = {"local": local, "quantum": quantum, "boundary": boundary}
    records = {key: module.generate() for key, module in modules.items()}
    artefacts = storage.files(records)
    if write:
        for key, module in modules.items():
            module.verify(records[key])
        (storage.ROOT / "data").mkdir(exist_ok=True)
    for name, raw in artefacts.items():
        path = storage.ROOT / name
        if write:
            path.write_bytes(raw)
        if path.read_bytes() != raw:
            raise ValueError(f"regeneration mismatch in {name}")
    expected = {storage.ROOT / key for key in artefacts if key.startswith("data/")}
    if set((storage.ROOT / "data").iterdir()) != expected:
        raise ValueError("unexpected data file")
    print(f"Byte-exact regeneration of {len(records)} certificates and SHA256SUMS")


if __name__ == "__main__":
    main()

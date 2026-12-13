"""Rebuild the finite proof corpus and replay all checks in an isolated interpreter."""

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]

import corpus
import coupling
import drift
import products
import recouple


EXPECTED = {
    "pairs": 36, "cg_blocks": 288, "cg": 2353, "reflection": 14, "cancellation": 46,
    "commutator_columns": 729, "z_commutator_columns": 1458, "casimir_columns": 729,
    "casimir_eigenvectors": 729, "coupled_ladder_steps": 1458,
    "row_norms": 729, "row_cross": 1624, "column_norms": 729, "column_cross": 1624,
    "selections": 57691, "forbidden": 55338, "triangle": 20094, "projection": 49240,
    "parity": 28007, "weight": 5241,
    "sixj_blocks": 1663, "sixj": 8470, "sixj_zeros": 38, "sixj_dots": 16940,
    "pentagons": 8264, "pentagon_terms": 14428, "pentagon_multiterm": 4586,
    "drift_per_format": 21,
}


def rebuild():
    data = corpus.Corpus()

    def dot(*args):
        data.emit(*products.job(*args))

    counts = dict(coupling.certify(data.record, dot, data.emit))
    counts.update(recouple.certify(data.record, dot))
    counts.update(drift.certify(data.record))
    if counts != EXPECTED:
        raise ValueError(f"coverage mismatch: {counts}")
    if data.jobs.count(b"\n") != counts["selections"] + 2*counts["cg"] + counts["sixj_dots"]:
        raise ValueError("missing native input")
    data.finish()
    print("exact", " ".join(f"{k}={v}" for k, v in counts.items()), "residuals=0")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true", help="write the canonical data files")
    parser.add_argument("--jobs", type=Path, help="export bounded integer jobs for native replay")
    parser.add_argument("--wide-jobs", type=Path, help="export equivalent 64-bit stress cases")
    args = parser.parse_args()
    data = rebuild()
    directory = ROOT / "data"
    if args.generate:
        directory.mkdir(exist_ok=True)
        for name, output in data.files.items():
            (directory / name).write_bytes(output)
    data.check(directory)
    if not args.generate:
        import faults
        import ladder_faults
        import recoupling_faults

        killed = {"ladder_faults": ladder_faults.run(), **recoupling_faults.run(), **faults.run(data)}
        print("mutations", " ".join(f"{k}={v}" for k, v in killed.items()), f"total={sum(killed.values())}")
    if args.jobs:
        args.jobs.write_bytes(data.jobs)
    if args.wide_jobs:
        args.wide_jobs.write_bytes(data.wide)
    print("PASS canonical regeneration and SHA-256")


if __name__ == "__main__":
    main()

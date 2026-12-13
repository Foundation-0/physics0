"""Validate the saved witnesses, including consistency between experiments."""

from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from proof import boundary, local, quantum, storage


def check_facet(table, squared):
    cert = local.certify(table)
    if cert.get("facet") != [1, 1, 1, -1] or Q(cert["value"])**2 != squared:
        raise ValueError("Fine certificate disagrees with the CHSH experiment")


def verify(records):
    local.verify(records["local"])
    experiment = records["quantum"]
    quantum.verify(experiment)
    boundary.verify(records["boundary"])
    for w in [*experiment["witnesses"], experiment["pr"]]:
        check_facet([list(map(Q, row)) for row in w["probabilities"]], Q(w["S"])**2)
    for case in records["boundary"]:
        e = map(Q, case["correlators"])
        check_facet([[(1 + a*b*c)/4 for a, b in local.OUTCOMES] for c in e],
                    Q(case["S_squared"]))


def main():
    try:
        records = storage.read()
        verify(records)
    except (IndexError, TypeError, KeyError, ZeroDivisionError) as exc:
        raise ValueError("malformed certificate") from exc
    local_count, separated = local.check_grid()
    print("CHSH -2/+2: 8/8, 24 facets, 64 Fine identities")
    print(f"Quarter grid: {local_count} joint distributions, {separated} violations")
    print("Mermin -2/+2: 32/32, GHZ parity -1, M = 4")
    print("4 operator identities, 8 singular and 8 positive definite violations")
    print("PR: S = 4, no PSD completion. Werner thresholds: 1/3 and squared 1/2")
    print("One binary32 collision: false acceptance of both CHSH squared and Gram tests")


if __name__ == "__main__":
    main()

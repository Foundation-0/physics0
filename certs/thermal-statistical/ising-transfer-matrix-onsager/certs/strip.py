"""Compare independent strip oracles, then retain compact polynomial witnesses."""

from copy import deepcopy

from . import loops, spins, transfer, walls


SIZES = ((2, 2), (2, 3), (3, 3), (3, 4), (4, 4))


def _evidence(rows, columns, torus):
    vertices = rows * columns
    edges = 2 * vertices - (0 if torus else rows + columns)
    closed = loops.closed(rows, columns, torus)
    high, expanded = loops.expand(vertices, edges, closed)
    return dict(
        direct=spins.partition(rows, columns, torus),
        matrix=transfer.partition(rows, columns, torus),
        expanded=expanded,
        high=high,
        closed=closed,
        dual=walls.domains(rows, columns, torus),
    )


def _certify(rows, columns, torus, *, direct, matrix, expanded, high, closed, dual):
    vertices = rows * columns
    edges = 2 * vertices - (0 if torus else rows + columns)
    geometry = (rows, columns, "torus" if torus else "open")
    if direct != matrix or direct != expanded:
        raise ValueError(f"Laurent coefficient mismatch on {geometry}")
    if sum(direct.values()) != 1 << vertices or direct.get(edges) != 2:
        raise ValueError(f"spin multiplicity mismatch on {geometry}")

    labels = {"00", "10", "01", "11"} if torus else {"00"}
    if dual.keys() != labels or closed != dual:
        raise ValueError(f"loop and wall edge sets differ on {geometry}")
    per_sector = (1 << (edges - vertices + 1)) // len(labels)
    histograms = {}
    for label, masks in dual.items():
        if len(masks) != per_sector:
            raise ValueError(f"wrong cycle space dimension on {geometry}")
        histogram = [0] * (edges + 1)
        for mask in masks:
            histogram[mask.bit_count()] += 1
        histograms[label] = histogram
    if high != [sum(counts) for counts in zip(*histograms.values())]:
        raise ValueError(f"high- and low-temperature coefficients differ on {geometry}")

    return {
        "rows": rows,
        "columns": columns,
        "boundary": geometry[2],
        "bonds": edges,
        "spin_states": sum(direct.values()),
        "laurent": {str(k): direct[k] for k in sorted(direct)},
        "even_by_size": high,
        "dual_sectors": histograms,
    }


def records():
    for rows, columns in SIZES:
        for torus in (False, True):
            yield _certify(rows, columns, torus, **_evidence(rows, columns, torus))


def mutations():
    """Exercise coefficient, homology and cardinality checks on real outputs."""
    killed = 0
    for torus in (False, True):
        original = _evidence(2, 3, torus)
        _certify(2, 3, torus, **original)
        faults = ["direct", "matrix", "expanded", "high", "closed", "dual", "drop"]
        if torus:
            faults.extend(["swap", "untwisted"])
        for fault in faults:
            bad = deepcopy(original)
            if fault in ("direct", "matrix", "expanded"):
                # Preserve the total spin count and the aligned ground states.
                a, b = sorted(bad[fault])[:2]
                bad[fault][a] -= 1
                bad[fault][b] += 1
            elif fault == "high":
                bad["high"][4] -= 1
                bad["high"][3] += 1
            elif fault in ("closed", "dual"):
                # Shift a wall without changing its size.
                masks = bad[fault]["00"]
                mask = min(masks - {0})
                masks.remove(mask)
                masks.add(mask << 1)
            elif fault == "drop":
                for path in ("closed", "dual"):
                    bad[path]["00"].remove(0)
                bad["high"][0] -= 1
            elif fault == "swap":
                dual = bad["dual"]
                dual["10"], dual["01"] = dual["01"], dual["10"]
            elif fault == "untwisted":
                bad["dual"] = {"00": bad["dual"]["00"]}
            try:
                _certify(2, 3, torus, **bad)
            except ValueError:
                killed += 1
            else:
                raise ValueError(f"undetected strip mutation {fault}, torus={torus}")
    return killed

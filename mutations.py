"""Exercise rejection paths independently of the on-disk checksums."""

from fractions import Fraction


def reject(check, value, label):
    try:
        check(value)
    except ValueError:
        return
    raise RuntimeError(f"accepted mutation at {label}")


def _changes(value, path, structure):
    """Yield one fault at a time, preserving all unaffected subtrees."""
    if type(value) is dict:
        if structure:
            yield path + ".extra", {**value, "extra": "0"}
        for key, item in value.items():
            here = f"{path}.{key}"
            if structure:
                yield here + " omitted", {k: v for k, v in value.items() if k != key}
            for label, change in _changes(item, here, structure):
                yield label, {**value, key: change}
    elif type(value) is list:
        if structure:
            yield path + " truncated", value[:-1]
        for i, item in enumerate(value):
            for label, change in _changes(item, f"{path}[{i}]", structure):
                yield label, value[:i] + [change] + value[i+1:]
    else:
        if structure:
            yield path + " type", True
        if type(value) is int:
            yield path, value + 1
        elif path.endswith("_bits"):
            yield path, f"{int(value, 16) ^ 1:08x}"
        elif path.endswith((".state", ".kind")):
            yield path, {"plasma": "magnetic", "magnetic": "streams", "streams": "plasma",
                         "stable": "unstable", "unstable": "stable",
                         "propagating": "evanescent", "evanescent": "propagating",
                         "cutoff": "propagating", "marginal": "stable",
                         "collapsed": "marginal"}[value]
        else:
            x = Fraction(value)
            yield path, str(x + (1 if x >= 0 else -1))
            if structure:
                yield path + " unreduced", f"{2*x.numerator}/{2*x.denominator}"


def _representatives(family, rows):
    if family == "rounding":
        yield from rows
    elif family == "shield":
        for split in (False, True):
            yield next(r for r in rows if r["period"] == 7 and ("r" in r) == split)
    else:
        seen = set()
        for r in rows:
            key = (r["kind"], len(r.get("species", ())), r.get("em", {}).get("state"),
                   r.get("state"), "roots" in r)
            if key not in seen:
                yield r
                seen.add(key)


def exercise(family, rows, verify, coverage):
    count = 0
    # Change every leaf of every certificate. On representatives, also
    # corrupt structure, primitive types and rational encodings.
    representatives = {id(r) for r in _representatives(family, rows)}
    for row in rows:
        for path, changed in _changes(row, row.get("kind", family), id(row) in representatives):
            reject(verify, changed, path)
            count += 1
    reject(coverage, rows[1:], "missing certificate")
    return count + 1

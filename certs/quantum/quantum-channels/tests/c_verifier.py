"""Exercise the standalone C channel verifier using the signed integer stream."""

from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[1]


def check(data, label, *, reject=False):
    result = subprocess.run(
        [str(ROOT / "build" / "certify")], input=data, capture_output=True, timeout=5
    )
    if result.returncode != int(reject) or result.stdout or bool(result.stderr) != reject:
        raise RuntimeError(
            f"{label} returned {result.returncode} with {result.stdout!r} {result.stderr!r}"
        )


def split_records(data):
    count, *values = map(int, data.split())
    start = 0
    for _ in range(count):
        n, k, _scale = values[start:start + 3]
        end = start + 3 + 4 * k * n**2 + 2 * n**4
        yield values[start:end]
        start = end
    if start != len(values):
        raise ValueError("incorrect stream length")


def encode(record):
    return b"1 " + b" ".join(str(x).encode("ascii") for x in record)


def changed(value):
    # Stay inside the permitted component bounds and change its square.
    return value - 1 if value > 0 else value + 1


def malformed(data, record):
    count, body = data.split(maxsplit=1)
    for token in (b"0", b"-1", b"101", b"+", b"--1", count + b".0",
                  count + b"e0", count + b"\x00", b"9" * 10000,
                  str(int(count) + 1).encode(), str(int(count) - 1).encode()):
        yield token + b" " + body
    yield b""
    yield data.rsplit(maxsplit=1)[0]
    for extra in (b"x", b"\x00", b"+1", b" 0", b" junk"):
        yield data.rstrip() + extra

    n, k, s = record[:3]
    for field, invalid in enumerate(((1, 4, -2), (0, 17, -1), (0, 101, -1))):
        for value in invalid:
            bad = record.copy()
            bad[field] = value
            yield encode(bad)

    choi = 3 + 2 * k * n**2
    dilation = choi + 2 * n**4
    for field, bound in ((3, s), (choi, s**2), (dilation, s)):
        for value in (bound + 1, -bound - 1, "1.0", "-"):
            bad = record.copy()
            bad[field] = value
            yield encode(bad)


def main():
    if not (ROOT / "build" / "certify").exists():
        subprocess.run(["make", "-s", "build/certify"], cwd=ROOT, check=True)
    data = (ROOT / "data" / "channels.txt").read_bytes()
    check(data, "original channel stream")
    records = list(split_records(data))
    components = coordinated = scales = 0
    for index, record in enumerate(records):
        check(encode(record), f"record {index}")
        n, k, s = record[:3]
        for field in range(3, len(record)):
            bad = record.copy()
            bad[field] = changed(record[field])
            check(encode(bad), f"record {index} field {field}", reject=True)
            components += 1

        # Change the same component in K_m[b,i] and V[b*k+m,i]. They still
        # agree, but a diagonal entry of the completeness sum must change.
        dilation = 3 + 2 * k * n**2 + 2 * n**4
        for offset in range(2 * k * n**2):
            m, rest = divmod(offset, 2 * n**2)
            b, column = divmod(rest, 2 * n)
            dest = dilation + 2 * n * (b * k + m) + column
            if record[3 + offset] != record[dest]:
                raise ValueError("inconsistent original dilation")
            bad = record.copy()
            bad[3 + offset] = bad[dest] = changed(record[dest])
            check(encode(bad), f"record {index} coordinated {offset}", reject=True)
            coordinated += 1

        bad = record.copy()
        bad[2] = s + 1 if s < 100 else s - 1
        check(encode(bad), f"record {index} scale", reject=True)
        scales += 1

    invalid = list(malformed(data, records[0]))
    for index, stream in enumerate(invalid):
        check(stream, f"malformed stream {index}", reject=True)
    rejected = components + coordinated + scales + len(invalid)
    print(f"C verifier passed {len(records)} records, rejected {rejected}/{rejected} "
          f"corruptions ({components} components, {coordinated} coordinated, "
          f"{scales} scales, {len(invalid)} malformed)")


if __name__ == "__main__":
    main()

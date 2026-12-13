"""The certificate format contains integers, strings, arrays and objects only."""

from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NAMES = ("local", "quantum", "boundary")


def validate(value):
    if type(value) is list:
        for v in value:
            validate(v)
    elif type(value) is dict:
        for k, v in value.items():
            if type(k) is not str:
                raise ValueError("non-string key")
            validate(v)
    elif type(value) not in (int, str):
        raise ValueError("invalid certificate scalar")


def encode(data):
    validate(data)
    return (json.dumps(data, sort_keys=True, indent=2) + "\n").encode("ascii")


def refuse(value):
    raise ValueError(f"invalid number {value!r}")


def decode(raw):
    data = json.loads(raw, parse_float=refuse, parse_constant=refuse)
    if encode(data) != raw:
        raise ValueError("non-canonical JSON or duplicate key")
    return data


def files(records):
    result = {f"data/{name}.json": encode(records[name]) for name in NAMES}
    result["SHA256SUMS"] = "".join(
        f"{sha256(raw).hexdigest()}  {path}\n" for path, raw in result.items()
    ).encode("ascii")
    return result


def read():
    return {key: decode((ROOT / "data" / (key + ".json")).read_bytes())
            for key in NAMES}

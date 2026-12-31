#!/usr/bin/env python3
"""make_manifest.py -- (re)write MANIFEST.json from the locked certificates (run once after generation).
Uses the trusted verifier: a certificate is listed only if it fully verifies."""
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verify_nc_sos_bell as V  # noqa: E402


def main():
    ents = []
    for cid in sorted(V.REGISTRY):
        fn = cid + ".json"
        with open(os.path.join(HERE, "certificates", fn), "rb") as fh:
            raw = fh.read()
        res = V.verify_certificate(raw, expected_id=cid)
        ents.append({"id": cid, "file": fn, "sha256": hashlib.sha256(raw).hexdigest(), "family": res["family"],
                     "npa_level": res["npa_level"], "upper_bound": res["upper_bound"],
                     "lower_bound": res["lower_bound"]})
    text = V.canonical_dumps({"schema": V.MANIFEST_SCHEMA, "certificates": ents})
    with open(os.path.join(HERE, "MANIFEST.json"), "w", encoding="ascii", newline="\n") as fh:
        fh.write(text)
    sys.stdout.write("wrote MANIFEST.json with %d entries\n" % len(ents))
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""Recreate the KS, SH and Lorenz JSON fixtures using CPU integer arithmetic."""
import json
from pathlib import Path
import runpy


if __name__ == "__main__":
    module = runpy.run_path(str(Path(__file__).with_name("pde_1d.py")))
    output = module["DIRECTORY"]
    output.mkdir(parents=True,exist_ok=True)
    for name,cert in module["cases"]():
        (output / (name+".json")).write_text(json.dumps(cert,indent=2)+"\n",encoding="utf-8")
        print(name,cert.get("r",cert.get("R2")))

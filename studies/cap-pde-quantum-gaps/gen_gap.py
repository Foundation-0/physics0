"""Write the exact rational gap witnesses. No numerical eigensolver is used."""
from pathlib import Path
import runpy

if __name__ == '__main__':
    api = runpy.run_path(str(Path(__file__).with_name('gap.py')))
    folder = api['BASE']
    folder.mkdir(parents=True, exist_ok=True)
    for name, data in api['certificates']().items():
        (folder / name).write_bytes(api['serialize'](data))

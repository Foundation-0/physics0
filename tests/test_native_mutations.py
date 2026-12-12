"""Compile each C mutation and compare its observable behavior to a checked control."""

import ctypes
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from thermocert import native, oracle


MUTATIONS = (
    # Flux divergence, cross coupling and periodic seams.
    ("row + w - 1,", "row,"),
    ("i + 1 : row,", "i + 1 : i,"),
    ("(du + dv) / 16", "(du - dv) / 16"),
    ("(du - dv) / 32", "(du + dv) / 32"),
    ("(du + dv) / 16", "(du + dv) / 17"),
    ("(du - dv) / 32", "(du - dv) / 31"),
    ("u[i] + a + b", "u[i] + a - b"),
    ("v[i] + a - b", "v[i] - a - b"),
    # Diagnostics, global inequalities and local flux checks.
    ("du += c - a", "du += c + a"),
    ("dv += d - b", "dv += d + b"),
    ("- c*c - d*d", "- c*c + d*d"),
    ("if (du || dv)", "if (du && dv)"),
    ("gain < 0 ?", "gain > 0 ?"),
    ("initial - other", "initial + other"),
    ("s > 0 ? 16 : 32", "s > 0 ? 32 : 16"),
    ("!= 2*outgoing", "!= outgoing"),
)


def compile_kernel(directory, index, source):
    output = directory / f"kernel{index}.so"
    subprocess.run([
        *shlex.split(os.environ.get("CC", "cc")), "-O3", "-std=c11", "-Wall",
        "-Wextra", "-Werror", "-pedantic", "-DTC_SCALAR_ONLY", "-fPIC", "-shared",
        "-I", str(ROOT / "csrc"), "-x", "c", "-", "-o", str(output),
    ], input=source, text=True, check=True)
    return native.Kernel(output)


class NativeMutations(unittest.TestCase):
    def test_compiled_mutants(self):
        source = (ROOT / "csrc/stencil.c").read_text(encoding="utf-8")
        start = oracle.initial(7, 5)
        end = oracle.step(7, 5, *start)
        gain = oracle.totals(*end)[2] - oracle.totals(*start)[2]

        def probe(kernel):
            old, new = native.buffers(35, start), native.buffers(35)
            kernel.step(0, 7, 5, old, new)
            delta = (ctypes.c_int64 * 3)()
            # Supply the correct output to the verifier even if the kernel is faulty.
            ok = kernel.lib.tc_check_step(7, 5, *old, *native.buffers(35, end), delta)
            diagnostic = tuple(delta)
            zero = native.buffers(2)
            codes = []
            for heat in ([1, 0], [1, -1]):
                fake = native.buffers(2, (heat, [0, 0]))
                codes.append(kernel.lib.tc_verify(2, 1, *zero, *fake, delta))
            return tuple(map(list, new)), ok, diagnostic, codes

        expected = end, 0, (0, 0, gain), [-4, -5]
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp).resolve()
            self.assertEqual(probe(compile_kernel(directory, 0, source)), expected)
            self.assertEqual(len(set(MUTATIONS)), 16)
            for index, (old, new) in enumerate(MUTATIONS, 1):
                with self.subTest(before=old, after=new):
                    self.assertEqual(source.count(old), 1)
                    mutant = compile_kernel(directory, index, source.replace(old, new))
                    self.assertNotEqual(probe(mutant), expected, "surviving C mutation")
        print(f"C mutations tested: {len(MUTATIONS)}")


if __name__ == "__main__":
    unittest.main()

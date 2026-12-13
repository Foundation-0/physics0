"""Check rational boundary terms, exact transfers and obstruction witnesses."""

from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]
from native import binary
from balance import front_speeds, rusanov, totals, update
from flux import Q as SCALE, evolve
from witnesses import binary32, witnesses


class BalanceTests(unittest.TestCase):
    def test_boundary_term(self):
        for n in (1, 2, 17, 1025):
            cells = [(Q(j, 7), 1 - j, 10) for j in range(n)]
            faces = [(j * j, Q(1, 3 + j), -j) for j in range(n + 1)]
            out = update(cells, faces, Q(1, 11))
            a, b = totals(cells), totals(out)
            self.assertEqual(tuple(11 * (v - u) for u, v in zip(a, b)),
                             (-n*n, Q(1, 3) - Q(1, n + 3), n))
            for end in (faces[-1], (0, 0, 0)):
                faces[0] = faces[-1] = end
                self.assertEqual(totals(update(cells, faces, Q(1, 11))), a)

    def test_burgers_and_euler(self):
        for boundary in ("periodic", "zero"):
            for cells in ([(2,), (1,), (-1,)], [(1, 1, 3), (2, -1, 2), (3, 0, 2)]):
                initial = totals(cells)
                for _ in range(4):
                    cells = rusanov(cells, Q(1, 10), 3, boundary)
                    self.assertEqual(totals(cells), initial)
                    self.assertTrue(all(type(x) is Q for cell in cells for x in cell))

    def test_exact_fixed_point_overlap(self):
        # All physical fluxes and transfers here are multiples of 2^-16.
        for boundary in ("periodic", "zero"):
            for cells in ([(2,), (-1,), (Q(3, 4),)],
                          [(Q(3, 2), Q(3, 8), 1), (Q(5, 4), -Q(5, 8), 1),
                           (Q(7, 4), 0, Q(3, 2))]):
                state = tuple([int(SCALE * x) for x in col] for col in zip(*cells))
                exact = rusanov(cells, Q(1, 8), 4, boundary, g=2)
                discrete = evolve(state, 1, boundary)
                for face, cell in zip(zip(*discrete), exact):
                    self.assertEqual(tuple(Q(x, SCALE) for x in face), cell)

    def test_invalid_arguments(self):
        for data in ([], [()], [(1,), (1, 2)], [(True,)], [(1.0,)]):
            with self.assertRaises(ValueError):
                totals(data)
        for args in (([(1,)], [(1,)], 1), ([(1,)], [(1, 2)] * 2, 1),
                     ([(1,)], [(1,)] * 2, 0)):
            with self.assertRaises(ValueError):
                update(*args)
        for cell in ((5,), (0, 1), (0, 0, 2), (1, 3, 2), (1, 1, 100)):
            with self.assertRaises(ValueError):
                rusanov([cell], Q(1, 8), 4)
        for args in ((1, 3), (1, 0), (Q(1, 8), 4, "free"), (Q(1, 8), 4, "zero", 1)):
            with self.assertRaises(ValueError):
                rusanov([(1,)], *args)

    def test_shock_speed(self):
        for left, right in ((2, 0), (3, 1), (Q(7, 3), Q(2, 5))):
            good, bad = front_speeds(left, right)
            self.assertEqual(good, Q(left + right, 2))
            self.assertEqual(bad, right)
            self.assertLess(bad, good)
        for pair in ((0, -1), (1, 1), (0, 1)):
            with self.assertRaises(ValueError):
                front_speeds(*pair)

    def test_pinned_front(self):
        # Fix inflow at 2. At a 2-to-0 jump the advective term vanishes
        # in every cell indefinitely. The conservative method gains 2*dt/dx.
        u = (2, 2, 0, 0, 0)
        dt = Q(1, 4)
        for _ in range(16):
            u = tuple(x - dt * x * (x - y) for x, y in zip(u, (2,) + u))
        self.assertEqual(u, (2, 2, 0, 0, 0))
        corrected = update([(x,) for x in u], [(Q(x*x, 2),) for x in (2,) + u], dt)
        self.assertEqual(totals(corrected), (sum(u) + 2 * dt,))
        self.assertEqual(corrected[2], (Q(1, 2),))


class PrecisionTests(unittest.TestCase):
    def test_rounding(self):
        ulp = Q(1, 2**23)
        for sign in (-1, 1):
            self.assertEqual(binary32(sign * (1 + ulp/2)), sign)
            self.assertEqual(binary32(sign * (1 + 3*ulp/2)), sign * (1 + 2*ulp))
        self.assertEqual(binary32(0), 0)
        for x in (1.0, True, Q(1, 2**127), 2**128, 2**128 - 1):
            with self.assertRaises(ValueError):
                binary32(x)

    def test_replay_and_native_drift(self):
        actual = witnesses()
        saved = json.loads((ROOT / "data" / "witnesses.json").read_text(encoding="ascii"))
        self.assertEqual(actual, saved)
        self.assertEqual(actual["near_sonic"]["pressure_ratio_minus_one"],
                         "469762055/6755399441055744")
        measured = subprocess.check_output([binary("contrast")], text=True)
        self.assertEqual(measured.strip(), actual["binary32_mass_change_1024_steps"])
        self.assertEqual(Q(measured.strip()), Q(51, 8388608))


if __name__ == "__main__":
    unittest.main()

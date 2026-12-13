"""Apply one source change at a time to a private copy of a numerical module."""

import json
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path
from types import ModuleType

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from maxwell import lorentz, scattering, tmz, yee


def lattice(m, known):
    g = m.YeeGrid((3, 3, 3), boundary="pec")
    if len(g.edges) != 36 or len(g.faces) != 54:
        return False
    # An oriented curl on a ramp distinguishes opposite sign conventions.
    g = m.YeeGrid((3, 3, 1), (Q(1, 2), Q(1, 3), 1))
    e = [3*i - 5*j if a == 2 else 0 for a, i, j, _ in g.edges]
    expected = tuple(((30 if j == 2 else -15), (12 if i == 2 else -6), 0)[a]
                     for a, i, j, _ in g.faces)
    return (g.curl(e) == expected and g.complex_residual() == 0 and
            m.rollout() == known["yee-periodic"] and m.rollout("pec") == known["yee-pec"])


def stability(m, known):
    for s, regime in ((999, "inside"), (1000, "edge"), (1001, "outside")):
        row = m.cfl((Q(1, 3), Q(1, 4)), Q(s, 10000), c=2)
        expected = dict(known["cfl-2-" + regime], c="2", dt=str(Q(s, 10000)))
        if row != expected:
            return False
    return True


def rounded(m, known):
    return all(m.drift(bits) == known[f"yee-binary{bits}"] for bits in (32, 64))


def matches(m, known, *kinds):
    return m.records() == [row for row in known.values() if row["kind"] in kinds]


def fields(m, known):
    return matches(m, known, "lorentz", "invalid-boost")


def spectrum(m, known):
    z = m.Gaussian
    general = ((z(1, 2), z(-3, 4)), (z(2, 7), z(-1, -3)))
    return (m.two_port(general)["gram12"] == "-18,11" and
            sum(k == Q(1, 9) for k, *_ in m.modes(3, 3, 1)) == 2 and
            matches(m, known, "guide", "port", "partial"))


def stencil(m, known):
    a = m.seed(11, 6, 5, monopole=True)
    b = m.step(11, 6, a)
    expected = [-1024] + [0]*9 + [1024] + [0]*55
    return (m.divergence(11, 6, b) == expected and
            matches(m, known, "tmz"))


GUARDS = {
    "this boost has irrational gamma", "inconsistent Lorentz factor",
    "boost speed must be below c", "transformation does not preserve the metric",
    "frame reduction failed", "field tensor must be antisymmetric",
    "field invariant changed", "composite transformation disagrees",
    "expected cancellation in binary64", "flux discrepancy",
    "outside fixed-point lattice",
}


# Old and new fragments must match exactly one site in the source.
CASES = [
    (yee, lattice, [
        ("d != axis if edge", "d == axis if edge"),
        ("else d == axis", "else d != axis"),
        ("range(1, n) if node", "range(0, n) if node"),
        ("(a + 1) % 3", "(a + 2) % 3"),
        ("(a + 2) % 3", "(a + 1) % 3"),
        ("p, c, b, 1", "p, c, b, -1"),
        ("p, b, c, -1", "p, b, c, 1"),
        ("p, a, a, 1", "p, a, (a+1)%3, 1"),
        ("p[axis] += offset", "p[axis] -= offset"),
        ("p[axis] %= self.shape[axis]", "p[axis] %= self.shape[axis] + 1"),
        ("(0, -sign)", "(0, sign)"),
        ("orientation / self.spacing[axis]", "orientation * self.spacing[axis]"),
        ("append((i, weight))", "append((i, -weight))"),
        ("Q(0)) + d * c", "Q(0)) + d + c"),
        ("v - dt * d", "v + dt * d"),
        ("v + dt * d", "v - dt * d"),
        ("self.transpose(h)", "self.transpose(magnetic)"),
        ("_dot(e, e) +", "_dot(e, e) -"),
        ("_dot(h0, h1)", "_dot(h1, h1)"),
        ("_dot(h0, h1)) / 2", "_dot(h0, h1)) / 4"),
    ]),
    (yee, stability, [
        ("(c * dt) ** 2", "dt ** 2"),
        ("1 / dx**2", "1 / dx"),
        ("2 - 4 * s2", "2 - 2 * s2"),
        ("trace**2 - 4", "trace**2 + 4"),
        ("s2 < 1 else", "s2 <= 1 else"),
        ("s2 == 1 else", "s2 > 1 else"),
        ("trace * amplitude - previous", "trace * amplitude + previous"),
        ("range(_steps(steps))", "range(_steps(steps) - 1)"),
    ]),
    (yee, rounded, [
        ("if bits == 32 else float", "if bits == 64 else float"),
        ("dt = cast(float(_DT))", "dt = float(_DT)"),
        ("total = cast(total +", "total = (total +"),
        ("cast(factor * total)", "(factor * total)"),
    ]),
    (lorentz, fields, [
        ("2 * t / (1 + t * t),", "t / (1 + t * t),"),
        ("(1 + t * t) / (1 - t * t)", "(1 - t * t) / (1 + t * t)"),
        ("1 / (1 - speed2)", "1 / (1 + speed2)"),
        ("-gamma * x for x", "gamma * x for x"),
        ("gamma2 / (gamma + 1)", "gamma / (gamma + 1)"),
        ("scale * u * v", "scale * u * u"),
        ("int(i == j) + scale", "int(i != j) + scale"),
        ("beta if i == axis", "beta if i != axis"),
        ("(1 - t * t) / (1 + t * t)", "(1 + t * t) / (1 + t * t)"),
        ("sin = 2 * t", "sin = -2 * t"),
        ("-sin, sin", "sin, sin"),
        ("u / c for u", "u * c for u"),
        ("Q(0), -x, -y, -z", "Q(0), x, -y, -z"),
        ("x, Q(0), -w, v", "x, Q(0), w, v"),
        ("y, w, Q(0), -u", "y, w, Q(0), u"),
        ("z, -v, u, Q(0)", "z, v, u, Q(0)"),
        ("c * row[0]", "row[0] / c"),
        ("f[3][2], f[1][3]", "f[2][3], f[1][3]"),
        ("_product(m, _antisymmetric(f))", "_product(_antisymmetric(f), m)"),
        ("_antisymmetric(f)), _transpose(m)", "_antisymmetric(f)), m"),
        ("_dot(e, e) - c * c", "_dot(e, e) + c * c"),
        ("_dot(b, b), _dot(e, b)", "_dot(b, b), _dot(b, e) * c"),
        ("_SIGN[i] * _SIGN[j]", "_SIGN[j]"),
        ("- f[0][2] * f[1][3]", "+ f[0][2] * f[1][3]"),
        ("+ f[0][3] * f[1][2]", "- f[0][3] * f[1][2]"),
        ("-c * c * contraction", "-c * contraction"),
        ("/ 2, c * pf", "/ 2, pf"),
        ("if i1 > 0 else \"magnetic-like\"", "if i1 < 0 else \"magnetic-like\""),
        ("if any(e + b)", "if not any(e + b)"),
        ("scale = c / max", "scale = c / min"),
        ("y * w - z * v", "z * v - y * w"),
        ("z * u - x * w", "z * u + x * w"),
    ]),
    (scattering, spectrum, [
        ("(m / a)**2", "(m * a)**2"),
        ("(n / b)**2", "(n / b)**3"),
        ("limit * a*a", "limit * a"),
        ("isqrt(int(limit * a*a)) + 1", "isqrt(int(limit * a*a))"),
        ("limit - (m/a)**2", "limit + (m/a)**2"),
        ("* b*b)) + 1", "* b*b))"),
        ("if m + n:", "if m * n:"),
        ("if m*n:", "if m+n:"),
        ("sorted(output)", "sorted(output, reverse=True)"),
        ("k2 - kc2", "kc2 - k2"),
        ("longitudinal > 0", "longitudinal >= 0"),
        ("longitudinal < 0", "longitudinal <= 0"),
        ("c*c*kc2 / 4", "c*kc2 / 4"),
        ("self.re + other.re", "self.re - other.re"),
        ("self.im + other.im", "self.im - other.im"),
        ("self.re * other.re -", "self.re * other.re +"),
        ("self.re * other.im +", "self.re * other.im -"),
        ("self.re, -self.im", "self.re, self.im"),
        ("self.re**2 + self.im**2", "self.re**2 - self.im**2"),
        ("a.norm2() + c.norm2()", "a.norm2() - c.norm2()"),
        ("b.norm2() + d.norm2()", "b.norm2() - d.norm2()"),
        ("a.conjugate() * b", "a * b"),
        ("c.conjugate() * d", "c * d"),
        ("(1-u) * (1-v) -", "(1-u) * (1-v) +"),
        ("int(b == c)", "int(b == c.conjugate())"),
        ("and w.norm2() == 0", "or w.norm2() == 0"),
        ("and det >= 0", "and det > 0"),
        ("2*ell + 1", "2*ell - 1"),
        ("weight * coefficient.norm2()", "weight * coefficient.re**2"),
        ("coefficient.re - scattering", "coefficient.re + scattering"),
        ("Q(weight, 4)", "Q(weight, 2)"),
        ("absorption >= 0", "absorption > 0"),
    ]),
    (tmz, stencil, [
        ("scale = 4**steps", "scale = 2**steps"),
        ("x % nx, y % ny", "x, y % ny"),
        ("x % nx, y % ny", "x % nx, y"),
        ("7*x*x + 3*x*y", "7*x*x - 3*x*y"),
        ("value - potential(x, y+1)", "value + potential(x, y+1)"),
        ("potential(x+1, y) - value", "potential(x+1, y) + value"),
        ("x*x - 2*y*y", "x*x + 2*y*y"),
        ("hx[0] += scale", "hy[0] += scale"),
        ("value // 2", "value // 4"),
        ("e0[k] - e0", "e0[k] + e0"),
        ("(k+nx) % n", "(k-nx) % n"),
        ("else k+1-nx", "else k"),
        ("- e0[k] for k", "+ e0[k] for k"),
        ("a + b for a, b in zip(x0", "a - b for a, b in zip(x0"),
        ("a + b for a, b in zip(y0", "a - b for a, b in zip(y0"),
        ("y1[k] - y1", "y1[k] + y1"),
        ("else k+nx-1", "else k"),
        ("+ x1[k-nx]", "- x1[k-nx]"),
        ("- x1[k]", "+ x1[k]"),
        ("zip(e0, de)", "zip(e0, dx)"),
        ("(i+1) % nx", "(i-1) % nx"),
        ("- x[j*nx+i]", "+ x[j*nx+i]"),
        ("((j+1) % ny)", "((j-1) % ny)"),
        ("- y[j*nx+i]", "+ y[j*nx+i]"),
    ]),
]


class MutationTests(unittest.TestCase):
    def test_targeted_faults(self):
        lines = (ROOT / "data" / "certificates.jsonl").read_bytes().splitlines()
        known = {row["id"]: row for row in map(json.loads, lines)}
        changed = set()
        killed = 0
        guards = 0
        for module, probe, changes in CASES:
            source = Path(module.__file__).read_text(encoding="utf-8")
            self.assertTrue(probe(module, known), "unmutated control failed")
            for old, new in changes:
                with self.subTest(module=module.__name__, original=old, replacement=new):
                    self.assertEqual(source.count(old), 1)
                    mutant = source.replace(old, new)
                    self.assertNotIn(mutant, changed)
                    changed.add(mutant)
                    # No code comes from records. Compile only the local source
                    # with the single, fixed edit above. Setup errors fail the test.
                    copy = ModuleType(module.__name__)
                    exec(compile(mutant, module.__file__, "exec"), copy.__dict__)
                    try:
                        accepted = probe(copy, known)
                    except (ArithmeticError, ValueError) as error:
                        # A valid probe may trip a mathematical guard. Incidental
                        # errors such as a division by zero do not count.
                        self.assertIn(type(error), (ArithmeticError, ValueError))
                        self.assertIn(str(error), GUARDS)
                        guards += 1
                    else:
                        self.assertFalse(accepted, "surviving source mutation")
                    killed += 1
        self.assertEqual(killed, 120)
        print(f"source mutations killed {killed}/{len(changed)} ({guards} guard failures)")


if __name__ == "__main__":
    unittest.main()

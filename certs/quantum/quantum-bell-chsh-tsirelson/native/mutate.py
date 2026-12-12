"""Emit separate, single-edit kernels for compilation on each instruction set."""

from pathlib import Path

EDITS = [
    ("invert_correlation", "sub(add(mm, pp), add(mp, pm))", "sub(add(mp, pm), add(mm, pp))"),
    ("chsh_sign", "sub(e, f)", "add(e, f)"),
    ("mermin_sign", "sub(READ(XXX), mixed)", "add(READ(XXX), mixed)"),
    *((f"miss_sum_{i}", "valid &= equal(total, d);",
       f"if (j != {i}) valid &= equal(total, d);") for i in range(4)),
    ("miss_a0", "valid &= equal(alice[0], alice[1]);", ""),
    ("miss_a1", "valid &= equal(alice[2], alice[3]);", ""),
    ("miss_b0", "valid &= equal(bob[0], bob[2]);", ""),
    ("miss_b1", "valid &= equal(bob[1], bob[3]);", ""),
    ("wrong_pair", "sub(dd, square(b))", "sub(dd, square(c))"),
    ("wrong_triple", "det3(d, a, b, e)", "det3(d, a, b, f)"),
    ("cycle_sign", "sub(mul(d, triangles), cycles)", "add(mul(d, triangles), cycles)"),
    ("reject_singular", "nonnegative(m[15])", "positive(m[15])"),
    ("leading_only", "psd &= nonnegative(m[j]);",
     "if ((j & (j + 1)) == 0) psd &= nonnegative(m[j]);"),
    ("allow_singular", "positive(m[1]) & positive(m[3]) & positive(m[7]) & positive(m[15])",
     "nonnegative(m[1]) & nonnegative(m[3]) & nonnegative(m[7]) & nonnegative(m[15])"),
]


def main():
    source = Path(__file__).with_name("kernel.c").read_text(encoding="ascii")
    head, signature, body = source.partition("void BACKEND(run)")
    if not signature:
        raise ValueError("missing kernel")
    print(head)
    for name, old, new in EDITS:
        if body.count(old) != 1 or old == new:
            raise ValueError(f"invalid source mutation {name}")
        print(f"static void BACKEND({name})" + body.replace(old, new))
    print("const struct mutant BACKEND(mutants)[] = {")
    for name, _, _ in EDITS:
        print(f'    {{"{name}", BACKEND({name})}},')
    print("    {NULL, NULL}\n};")


if __name__ == "__main__":
    main()

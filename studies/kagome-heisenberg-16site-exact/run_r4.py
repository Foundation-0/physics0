"""Run three isolated complete replays. Monitor aggregate Linux process-tree RSS."""

from pathlib import Path
import sys, os, subprocess, time, hashlib, platform, signal, tempfile, ast

os.chdir(Path(__file__).resolve().parent)
os.environ["CUDA_VISIBLE_DEVICES"] = ""
script = "verify_kagome_exact.py"


def sha(x):
    return hashlib.sha256(x).hexdigest()


def tree_rss(pid):
    stack = [pid]
    kb = 0
    while stack:
        p = stack.pop()
        try:
            stat = Path(f"/proc/{p}/status").read_text().splitlines()
            kb += sum(
                int(line.split()[1]) for line in stat if line.startswith("VmRSS:")
            )
            for childfile in Path(f"/proc/{p}/task").glob("*/children"):
                stack.extend(map(int, childfile.read_text().split()))
        except (FileNotFoundError, ProcessLookupError):
            pass
    return kb


def run(mode, out):
    start = time.monotonic_ns()
    peak = 0
    disk = 0
    args = [sys.executable, *mode.split(), script]
    with (
        tempfile.TemporaryDirectory(dir=".") as d,
        open(out + ".out", "wb") as fo,
        open(out + ".err", "wb") as fe,
    ):
        p = subprocess.Popen(
            args,
            stdout=fo,
            stderr=fe,
            start_new_session=True,
            env=dict(os.environ, TMPDIR=os.path.abspath(d)),
        )
        while p.poll() is None:
            peak = max(peak, tree_rss(p.pid))
            try:
                disk = max(
                    disk, sum(a.stat().st_size for a in Path(d).glob("kagome-*/*"))
                )
            except FileNotFoundError:
                pass
            if (peak << 10) + disk > 9 * 2**30:
                os.killpg(p.pid, signal.SIGKILL)
                raise RuntimeError("memory guard")
            time.sleep(0.25)
    ms = (time.monotonic_ns() - start) // 10**6
    data = Path(out + ".out").read_bytes()
    err = Path(out + ".err").read_bytes()
    return (
        f"{mode}  rc={p.returncode}  stderr_bytes={len(err)}  SHA256={sha(data)}  wall_ms={ms}  peak_RSS_KiB={peak}  peak_scratch_bytes={disk}",
        p.returncode,
        err,
        data,
    )


def main():
    Path("r4").mkdir(exist_ok=True)
    src = Path(script).read_bytes()
    violations = [
        n
        for n in ast.walk(ast.parse(src))
        if isinstance(n, ast.Assert)
        or isinstance(n, ast.Constant)
        and type(n.value) is float
        or isinstance(n, ast.Name)
        and n.id == "float"
    ]
    if violations:
        raise RuntimeError("verifier syntax scan")
    h = sha(src)
    info = [
        "Full exact replay on "
        + platform.python_implementation()
        + " "
        + platform.python_version(),
        "CPU only, CUDA_VISIBLE_DEVICES empty. Fresh scratch directory each pass.",
        "Peak summed VmRSS of process tree sampled every 250 ms, scratch logical bytes tracked separately.",
        script + "  SHA256=" + h,
        "certificate/meta.json  SHA256="
        + sha(Path("certificate/meta.json").read_bytes()),
        "AST scan found zero asserts, float constants or float names.",
    ]
    orig = None
    for i, mode in enumerate(["-I -B", "-I -O -B", "-I -B -W error"], 1):
        summary, rc, err, data = run(mode, "r4/pass" + str(i))
        print(summary, flush=True)
        if (
            rc
            or err
            or not data.endswith(b"PASS\n")
            or orig is not None
            and data != orig
            or h != sha(Path(script).read_bytes())
        ):
            raise RuntimeError("parity failure")
        orig = data
        info.append(summary)
        Path("R4.txt").write_text("\n".join(info) + "\n")
    with open("R4.txt", "a") as f:
        f.write("PASS, byte-identical stdout in all three modes\n\n" + orig.decode())


if __name__ == "__main__":
    main()

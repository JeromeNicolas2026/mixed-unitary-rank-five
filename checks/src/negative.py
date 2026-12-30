"""Fault-injection tests. They are separate from the proof."""

import io
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stdout
from pathlib import Path

from flint import arb, ctx

import build
import verify


def check(failed, label):
    if not failed:
        raise AssertionError("Unexpected success: " + label)
    print("Rejected as expected: " + label, flush=True)


def omitted(args):
    exe, output, number = args
    p = subprocess.run(
        [exe, output / "intervals.txt", output / f"bad{number}.txt", str(number)],
        capture_output=True,
        check=False,
        text=True,
    )
    return p.returncode == 1 and "INCOMPLETE" in p.stdout and "unresolved box" in p.stdout


def main(directory, output, exe, workers):
    ctx.prec = 360
    d = json.loads((directory / "seed.json").read_text())
    a = build.lengths(d["lengths"])
    X = build.newton(build.initial(d, a), a, False)
    assert X and build.krawczyk(X, a)[0]
    X[0] = build.midpoint(X[0] + arb("1e-30"))
    check(not build.krawczyk(X, a)[0], "114-variable center shifted by 1e-30")
    # These are convergence diagnostics only, not proofs of impossibility.
    for seed, label in [
        (json.loads((directory / "symmetric.json").read_text()), "nearly symmetric starting data"),
        (dict(d, lengths=[616] + d["lengths"][1:]), "a1 changed to 616 with the old seed"),
    ]:
        a = build.lengths(seed["lengths"])
        X = build.newton(build.initial(seed, a), a, False)
        check(X is None or not build.krawczyk(X, a)[0], label)
    d = json.loads((directory / "example.json").read_text())
    with redirect_stdout(io.StringIO()):
        box, _PH = verify.local(d, directory / "table.txt")
    values = [v.mid().str(60, radius=False) for v in box[:19]]
    verify.start_worker(values, [])
    t = [float(v) for v in d["contacts"][2]]
    pi = 3.141592653589793
    c = tuple(round(((t[k] - t[5] + pi) % (2 * pi) - pi) * 2**20) / 2**20 for k in range(3))
    # A small box containing contact 3 cannot be dismissed with any
    # hint when we give the verifier no certified uniqueness boxes.
    for hint in "RVGC":
        try:
            verify.verify_leaf((c, (2.0 ** (-14),) * 3, 2, -1, hint))
        except ArithmeticError:
            check(True, "unprotected contact 3 with hint " + hint)
        else:
            check(False, "unprotected contact 3 with hint " + hint)
    with ThreadPoolExecutor(max_workers=min(4, workers)) as pool:
        numbers = (1, 3, 12, 19)
        for n, failed in zip(numbers, pool.map(omitted, [(exe, output, n) for n in numbers])):
            check(failed, f"cover generator with contact {n} omitted")
    print("All 11 negative tests passed.")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4]))

"""Recompute selected local checks from the paper in separate Python processes."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           OMP_NUM_THREADS="1", PYTHONUTF8="1")
for key in ("PYTHONOPTIMIZE", "PYTHONPATH"):
    ENV.pop(key, None)


def run(directory, *args):
    subprocess.run(args, cwd=directory, env=ENV, check=True)


def python(directory, *args):
    run(directory, sys.executable, "-Bu", *args)


def signs():
    print("Checking the cap cells and sign estimates.", flush=True)
    python(HERE / "signs", "signos768.py")


def bell():
    signs()
    for module in ("geometria", "margenes", "ecuador", "directos", "complementos"):
        filename = module + "763.py"
        print(filename, flush=True)
        python(HERE / "near_bell", filename)


def panels():
    with tempfile.TemporaryDirectory() as work:
        directory = Path(work) / "panels"
        shutil.copytree(HERE / "panels", directory)
        run(directory, "g++", "-std=c++17", "-O3", "-fno-fast-math",
            "-ffp-contract=off", "-fsanitize=signed-integer-overflow",
            "-fno-sanitize-recover=all", "-o", "producto", "producto.cpp")
        python(directory, "-c", "from auditoria import derivadas, panel, bands\n"
               "assert len(bands) == 8\nderivadas()\n"
               "print([panel(i, True) for i in range(len(bands))])")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to run these checks.")
    actions = {"near-bell": bell, "signs": signs, "panels": panels,
               "sectors": lambda: python(HERE, "sectors.py")}
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("task", choices=actions)
    selected = ap.parse_args().task
    actions[selected]()
    print("Completed selected checks only (" + selected + ").")

"""Rebuild and check every saved transcript. All temporary files stay beside this script."""
import ast
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
TESTS = (("verify_constants.py", "constants.txt"),
         ("verify_peeling.py", "peeling.txt"),
         ("verify_stationary.py", "stationary.txt"))


def run(args):
    result = subprocess.run(args, cwd=str(ROOT), stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if not (result.returncode == 0):
        raise RuntimeError("{} failed with status {}\n{}".format(args[0], result.returncode, result.stderr.decode()))
    if not (result.stderr == b""):
        raise RuntimeError("unexpected stderr: " + result.stderr.decode())
    return result.stdout


def compare(stdout, filename):
    if not (stdout == (ROOT / filename).read_bytes()):
        raise RuntimeError("output differs from " + filename)


def main():
    for name in ["verify.py"] + [name for name, _ in TESTS]:
        tree = ast.parse((ROOT / name).read_text())
        if not (all(not isinstance(node, ast.Assert) for node in ast.walk(tree))):
            raise RuntimeError("optimization-sensitive check in " + name)
    for script, transcript in TESTS:
        for flags in (["-I", "-B"], ["-O"]):
            compare(run([sys.executable] + flags + [script]), transcript)
        print(script + " matched " + transcript + " under -I -B and -O")
    compiler = shutil.which("clang++") or shutil.which("c++")
    if not (compiler):
        raise RuntimeError("a C++20 compiler is required")
    with tempfile.TemporaryDirectory(dir=str(ROOT), prefix=".verify_") as build:
        executable = str(Path(build) / "graphs")
        run([compiler, "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-DNDEBUG",
             "verify_graphs.cpp", "-o", executable])
        compare(run([executable]), "graphs.txt")
    print("C++20 release build, checks enabled with -DNDEBUG, matched graphs.txt")
    print("all four transcripts reproduced")


if __name__ == "__main__":
    main()

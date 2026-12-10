"""Run every local certificate and compare the two Python interpreter modes."""

import ast
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def check(ok, message):
    if not (ok):
        raise RuntimeError(message)


def run(command, root):
    result = subprocess.run(
        command,
        cwd=str(root),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    if not (result.returncode == 0 and not result.stderr):
        raise RuntimeError(
            "verification command failed: %s\n%s"
            % (" ".join(map(str, command)), result.stderr.decode())
        )
    return result.stdout


def main():
    root = Path(__file__).resolve().parent
    files = sorted(root.glob("verify*.py"))
    for path in files:
        tree = ast.parse(path.read_text(), filename=path.name)
        check(
            not any(isinstance(n, ast.Assert) for n in ast.walk(tree)),
            "bare assert in " + path.name,
        )
    print("AST checked: %d Python files, zero bare asserts" % len(files), flush=True)
    for path in files:
        if path.name == "verify.py":
            continue
        first = run([sys.executable, "-I", "-B", path.name], root)
        second = run([sys.executable, "-O", path.name], root)
        check(first == second, "Python mode difference in " + path.name)
        print(path.name + " (identical output in both modes)")
        print(first.decode().rstrip(), flush=True)
    flags = ["-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-DNDEBUG"]
    with tempfile.TemporaryDirectory(prefix=".c2k-check-", dir=str(root)) as temp:
        for path in sorted(root.glob("verify*.cpp")):
            exe = Path(temp) / path.stem
            run([os.environ.get("CXX", "c++"), *flags, str(path), "-o", str(exe)], root)
            output = run([str(exe)], root).decode().splitlines()
            if path.name == "verify_blocks.cpp":
                summaries = [
                    line
                    for line in output
                    if "rectangles" in line
                    or any(
                        ("box %dx%d " % (d, d)) in line
                        and line.startswith("k=%d " % (d + 1))
                        for d in range(3, 8)
                    )
                ]
                check(
                    len(output) == 1 + sum(d * (d + 1) // 2 for d in range(3, 8)),
                    "box count",
                )
                print(path.name + " (%d endpoint boxes)" % (len(output) - 1))
                print("\n".join(summaries))
            else:
                print(path.name)
                print("\n".join(output))
    print("All computations completed.")


if __name__ == "__main__":
    main()

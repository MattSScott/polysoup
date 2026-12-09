"""Every check on the engine, in order: lint, format, types, tests. Run from discrete/model/python/:
uv run python -m polysoup.tests      (exits non-zero on the first failure)"""

import subprocess
import sys

CHECKS = [
    ("lint", ["ruff", "check", "polysoup"]),
    ("format", ["ruff", "format", "--check", "polysoup"]),
    ("types", ["pyright", "-p", "."]),
    ("tests", ["pytest", "-q", "polysoup/tests"]),
]

for name, command in CHECKS:
    if subprocess.run([sys.executable, "-m", *command]).returncode != 0:
        sys.exit(f"polysoup: {name} failed")
print("polysoup: lint, format, types and tests pass")

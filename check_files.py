"""Verify the archived files before running any certificate replay."""

from hashlib import sha256
from pathlib import Path
import sys


def main():
    root = Path(__file__).resolve().parent
    manifest = (root / "SHA256SUMS.txt").read_text(encoding="utf-8")
    failures = []
    entries = manifest.splitlines()
    for line in entries:
        digest, name = line.split("  ", 1)
        path = root / name
        if not path.is_file() or sha256(path.read_bytes()).hexdigest() != digest:
            failures.append(name)
    if failures:
        print("Missing or changed files", *failures, sep="\n", file=sys.stderr)
        return 1
    print(f"All {len(entries)} file checksums match.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

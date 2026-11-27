#!/usr/bin/env python3
"""Build release assets from a Git tag using only committed bytes."""

import argparse
import gzip
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import tarfile
from io import BytesIO

EVIDENCE = (
    "evidence/routeA-full",
    "evidence/routeA-exact",
    "evidence/routeA-comparison",
    "evidence/routeA-degree-budget",
    "audit/route_a/negative",
)


def git(*args):
    return subprocess.check_output(["git", *args])


def archive(commit, prefix, paths=()):
    return git(
        "-c", "tar.umask=0022", "archive", "--format=tar",
        f"--prefix={prefix}/", commit, "--", *paths,
    )


def inspect(raw):
    """Require regular source files and relative paths in the archives."""
    with tarfile.open(fileobj=BytesIO(raw), mode="r:") as tar:
        for member in tar:
            if not (member.isdir() or member.isfile()):
                raise ValueError(f"Unexpected entry type: {member.name}")
            path = Path(member.name)
            if path.is_absolute() or ".." in path.parts:
                raise ValueError(f"Unsafe archive path: {member.name}")
            if member.isfile() and (
                path.name.startswith(".env") or
                path.suffix in {".zip", ".gz", ".tgz", ".tar", ".xz", ".zst", ".7z"}
            ):
                raise ValueError(f"Unexpected archive or environment file: {member.name}")


def write_archive(path, raw):
    with path.open("xb") as output:
        with gzip.GzipFile(filename="", fileobj=output, mode="wb", mtime=0) as compressed:
            compressed.write(raw)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag", help="Existing local tag for the release")
    parser.add_argument("destination", type=Path, help="New output directory")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", args.tag):
        parser.error("Use a single tag name containing letters, digits, dots, hyphens or underscores.")
    commit = git("rev-parse", "--verify", f"refs/tags/{args.tag}^{{commit}}").decode().strip()
    name = f"bck-sign-uncertainty-highd-lean4-{args.tag}"
    bundles = {
        f"{name}-source": archive(commit, name),
        f"{name}-evidence": archive(commit, f"{name}-evidence", EVIDENCE),
    }
    for raw in bundles.values():
        inspect(raw)

    args.destination.mkdir()
    for stem, raw in bundles.items():
        write_archive(args.destination / f"{stem}.tar.gz", raw)
    (args.destination / "SOURCE-COMMIT.txt").write_text(f"{commit}\n", encoding="ascii")
    sums = []
    for path in sorted(args.destination.iterdir()):
        with path.open("rb") as stream:
            digest = sha256(stream.read()).hexdigest()
        sums.append(f"{digest}  {path.name}\n")
    (args.destination / "SHA256SUMS").write_text("".join(sums), encoding="ascii")


if __name__ == "__main__":
    main()

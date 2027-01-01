"""Inspect, split and rejoin the final paper's results ZIP. No network access."""
import argparse
import hashlib
import re
import sys
import zipfile
from collections import Counter
from pathlib import Path, PurePosixPath

PART = 1536 * 1024**2
BUFFER = 4 * 1024**2
MANIFEST = "results.sha256"
EXPECTED = {"C02_HER_R5_inner", "C04_single_method", "inner_with_baselines",
            "real_data", "safeguard_ablation", "selected", "study"}
PRIVATE = {"dataset", "datasets", "prepared", "instances", "initials", "raw", ".git"}


def inspect(path):
    groups, review, unusual = Counter(), Counter(), Counter()
    with zipfile.ZipFile(path) as archive:
        for entry in archive.infolist():
            name = entry.filename.replace(chr(92), "/")
            item = PurePosixPath(name)
            if (item.is_absolute() or ".." in item.parts or ":" in name or
                    ((entry.external_attr >> 16) & 0o170000) == 0o120000):
                raise ValueError(f"Unsafe ZIP entry: {name}")
            if entry.is_dir():
                continue
            groups[item.parts[0]] += 1
            parts = set(x.lower() for x in item.parts)
            if (PRIVATE & parts or item.name.lower() == "emails.csv" or
                    item.suffix.lower() in {".pem", ".key", ".env", ".pfx", ".p12"}):
                review[item.parent.as_posix()] += 1
            if item.suffix.lower() not in {".mat", ".csv", ".pdf", ".eps", ".png",
                                          ".fig", ".txt", ".json", ".md", ".log"}:
                unusual[item.suffix.lower() or "(no extension)"] += 1
        print("Files by top-level directory:", dict(groups))
        if not groups:
            raise ValueError("The archive is empty.")
        if set(groups) != EXPECTED:
            print("Check the archive root. Missing:", sorted(EXPECTED - groups))
            print("Other entries:", sorted(groups.keys() - EXPECTED))
        if review:
            print("Review inputs and potentially private files before sharing:",
                  list(review)[:12], f"({len(review)} directories)")
        if unusual:
            print("Check other file types:", dict(unusual))
        print("Review raw data rights, local paths and MAT contents separately.")
        print("This inventory examines names only. Nothing was uploaded.")


def split(path, out):
    inspect(path)
    size = path.stat().st_size
    n = (size + PART - 1) // PART
    if n > 999:
        raise ValueError("Too many volumes for a single release.")
    out.mkdir(parents=True, exist_ok=True)
    parts = [out / f"results.zip.{i:03d}" for i in range(1, n + 1)]
    if list(out.glob("results.zip.*")) or (out / MANIFEST).exists():
        raise FileExistsError("Choose an empty directory for the new volumes.")
    whole, lines, made = hashlib.sha256(), [], []
    try:
        with path.open("rb") as source:
            for index, name in enumerate(parts):
                remaining = min(PART, size - index * PART)
                digest = hashlib.sha256()
                with name.open("xb") as target:
                    made.append(name)
                    while remaining:
                        block = source.read(min(BUFFER, remaining))
                        if not block:
                            raise ValueError("Input changed during splitting.")
                        target.write(block)
                        remaining -= len(block)
                        whole.update(block)
                        digest.update(block)
                lines.append(f"{digest.hexdigest()}  {name.name}")
                print(name, name.stat().st_size, "bytes")
            if source.read(1):
                raise ValueError("Input changed during splitting.")
        lines.append(f"{whole.hexdigest()}  results.zip")
        with (out / MANIFEST).open("x", encoding="ascii", newline="\n") as target:
            made.append(out / MANIFEST)
            target.write("\n".join(lines) + "\n")
        print(out / MANIFEST)
    except BaseException:
        for created in made:
            created.unlink(missing_ok=True)
        raise


def join(folder):
    lines = (folder / MANIFEST).read_text(encoding="ascii").splitlines()
    if not 2 <= len(lines) <= 1000:
        raise ValueError("Invalid checksum manifest.")
    expected = [f"results.zip.{i:03d}" for i in range(1, len(lines))]
    for line, name in zip(lines, expected + ["results.zip"]):
        if not re.fullmatch(r"[0-9a-f]{64}  " + re.escape(name), line):
            raise ValueError("Unexpected checksum entry for " + name)
    target = folder / "results.zip"
    whole = hashlib.sha256()
    with target.open("xb") as output:
        try:
            for name, line in zip(expected, lines):
                digest = hashlib.sha256()
                with (folder / name).open("rb") as source:
                    for block in iter(lambda: source.read(BUFFER), b""):
                        digest.update(block)
                        whole.update(block)
                        output.write(block)
                if digest.hexdigest() != line[:64]:
                    raise ValueError("Checksum mismatch: " + name)
            if whole.hexdigest() != lines[-1][:64]:
                raise ValueError("Checksum mismatch for the reconstructed archive.")
            output.flush()
        except BaseException:
            output.close()
            target.unlink(missing_ok=True)
            raise
    print("Verified", target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    actions.add_parser("check").add_argument("archive", type=Path)
    cmd = actions.add_parser("split")
    cmd.add_argument("archive", type=Path)
    cmd.add_argument("output", type=Path, nargs="?", default=Path("release-assets"))
    actions.add_parser("join").add_argument("folder", type=Path, nargs="?", default=Path("."))
    args = parser.parse_args()
    if args.action == "split":
        split(args.archive, args.output)
    elif args.action == "join":
        join(args.folder)
    else:
        inspect(args.archive)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, zipfile.BadZipFile) as exc:
        sys.exit(str(exc))

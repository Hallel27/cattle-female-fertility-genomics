#!/usr/bin/env python3

from pathlib import Path
import tarfile
import gzip


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent

ARCHIVE = PROJECT_ROOT / "08_public_datasets" / "GSE74076_RAW.tar"
OUTPUT_DIR = PROJECT_ROOT / "08_public_datasets" / "GSE74076"


if not ARCHIVE.exists():
    raise FileNotFoundError(f"Archive not found: {ARCHIVE}")


OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# Extract archive
with tarfile.open(ARCHIVE, "r") as tar:
    members = [
        m for m in tar.getmembers()
        if m.name.endswith(".txt.gz")
    ]

    tar.extractall(
        path=OUTPUT_DIR,
        members=members
    )


# Verify extracted files
files = sorted(OUTPUT_DIR.glob("*.txt.gz"))

if len(files) != 26:
    raise ValueError(
        f"Expected 26 sample files, found {len(files)}"
    )


# Gzip integrity QC
for file in files:
    with gzip.open(file, "rb") as fh:
        while fh.read(1024 * 1024):
            pass


print(f"Archive: {ARCHIVE}")
print(f"Output directory: {OUTPUT_DIR}")
print(f"Extracted sample files: {len(files)}")
print("Expected sample files: 26")
print("Gzip integrity: PASS")
print("GSE74076 preparation QC: PASS")

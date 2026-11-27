import pandas as pd
import subprocess
from pathlib import Path

input_bed = Path("canadian_holstein_fertility_S2_UMD3.1.bed")
refseq_bed = Path("canadian_holstein_fertility_S2_UMD3.1_refseq.bed")
chain_file = Path("UMD3.1_to_ARS-UCD2.0.over.chain.gz")
output_bed = Path("canadian_holstein_fertility_S2_ARS-UCD2.0.bed")
unmapped_bed = Path("canadian_holstein_fertility_S2_unmapped.bed")
liftover_executable = Path.cwd() / "liftOver"

chrom_map = {
    "chr5": "AC_000162.1",
    "chr13": "AC_000170.1",
    "chr14": "AC_000171.1",
    "chr17": "AC_000174.1",
    "chr21": "AC_000158.1",
}

df = pd.read_csv(
    input_bed,
    sep="\t",
    header=None,
    names=["chrom", "start", "end", "name"]
)

original_records = len(df)

df["chrom"] = df["chrom"].map(chrom_map)

if df["chrom"].isna().any():
    raise ValueError("One or more chromosomes are missing from the RefSeq mapping.")

df.to_csv(
    refseq_bed,
    sep="\t",
    header=False,
    index=False
)

print(f"Created RefSeq BED: {refseq_bed}")
print(f"Records: {len(df)}")

subprocess.run(
    [
        str(liftover_executable),
        str(refseq_bed),
        str(chain_file),
        str(output_bed),
        str(unmapped_bed),
    ],
    check=True
)

mapped_records = sum(1 for _ in open(output_bed))
unmapped_lines = sum(1 for _ in open(unmapped_bed))

print("\nLiftOver completed.")
print(f"Original records: {original_records}")
print(f"Mapped records: {mapped_records}")
print(f"Unmapped diagnostic lines: {unmapped_lines}")

if mapped_records == original_records and unmapped_lines == 0:
    print("QC PASS: 100% of input records mapped to ARS-UCD2.0.")
else:
    print("QC WARNING: Mapping requires further inspection.")

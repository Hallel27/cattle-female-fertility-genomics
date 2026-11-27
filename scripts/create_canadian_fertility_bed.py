import pandas as pd

input_file = "canadian_holstein_fertility_S2_raw.csv"
output_file = "canadian_holstein_fertility_S2_UMD3.1.bed"

df = pd.read_csv(input_file)

bed = pd.DataFrame({
    "chrom": "chr" + df["Chromosome"].astype(str),
    "start": df["Position"] - 1,
    "end": df["Position"],
    "name": df["SNPID"]
})

bed.to_csv(output_file, sep="\t", header=False, index=False)

print(f"Created: {output_file}")
print(f"Records: {len(bed)}")
print("\nFirst 5 records:")
print(bed.head().to_string(index=False))

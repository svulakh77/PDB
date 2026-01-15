import pandas as pd

INFILE = "EodNE7VPS3typEQA.txt"      # change if your filename differs
OUTFILE = "editing_points.csv"

# Read VEP tab-delimited output
df = pd.read_csv(INFILE, sep="\t", dtype=str)

# Keep rows that actually have a protein position and amino-acid info
# VEP uses "-" for missing values in many columns
df = df[(df["Protein_position"].notna()) & (df["Protein_position"] != "-")]
df = df[(df["Amino_acids"].notna()) & (df["Amino_acids"] != "-")]

# Optional but recommended: keep only coding-type consequences
# (You can add/remove consequences depending on what you want)
coding_terms = {"missense_variant", "synonymous_variant", "stop_lost", "stop_gained", "start_lost"}
df = df[df["Consequence"].str.split(",").apply(lambda xs: any(x in coding_terms for x in xs if isinstance(xs, list)))]

# Choose UniProt ID: prefer curated Swiss-Prot, otherwise use TrEMBL
def pick_uniprot(row):
    sp = row.get("SWISSPROT", "-")
    tr = row.get("TREMBL", "-")
    if pd.notna(sp) and sp != "-" and sp != "":
        return sp
    if pd.notna(tr) and tr != "-" and tr != "":
        return tr
    return ""

df["UniProt"] = df.apply(pick_uniprot, axis=1)
df = df[df["UniProt"] != ""]

# Parse amino acids:
# - missense usually looks like "Q/R"
# - synonymous can look like "L" (same AA)
def split_aas(aas):
    aas = str(aas)
    if "/" in aas:
        ref, alt = aas.split("/", 1)
        return ref, alt
    # if it's a single letter (synonymous), treat ref=alt
    return aas, aas

df[["RefAA", "AltAA"]] = df["Amino_acids"].apply(lambda x: pd.Series(split_aas(x)))

# Prefer MANE Select transcript rows if present for a given variant
# Use Uploaded_variation as the "site ID" key (it’s in your file):contentReference[oaicite:1]{index=1}
df["is_mane"] = df["MANE_SELECT"].notna() & (df["MANE_SELECT"] != "-")

# Sort so MANE rows come first, then drop duplicates per site
site_key = "#Uploaded_variation"
df = df.sort_values([site_key, "is_mane"], ascending=[True, False])
df = df.drop_duplicates(subset=[site_key], keep="first")

# Build the “points table”
out = df[["SYMBOL", "UniProt", "Protein_position", "RefAA", "AltAA", "Consequence", "HGVSp", "MANE_SELECT"]].copy()
out = out.rename(columns={
    "SYMBOL": "Gene",
    "Protein_position": "ProteinPos",
    "MANE_SELECT": "MANE_Select_RefSeq"
})

# Protein position should be integer-like; coerce safely
out["ProteinPos"] = pd.to_numeric(out["ProteinPos"], errors="coerce").astype("Int64")
out = out.dropna(subset=["ProteinPos"])

out.to_csv(OUTFILE, index=False)
print(f"Wrote {OUTFILE} with {len(out)} rows")

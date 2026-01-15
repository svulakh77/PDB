import csv

INFILE = "Supplementary_Data_2.csv"
OUTFILE = "vep_input.txt"
import csv

with open(INFILE, newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f)
    print(reader.fieldnames)

# Column names EXACTLY as in your CSV
COL_CHR = "\ufeffChromosome"
COL_POS = "Postion"   # note the typo in the CSV
COL_STRAND = "Strand"
COL_GENE = "GeneName"

ALLELE = "A/G"        # A-to-I editing treated as A->G

def strip_chr(chrom):
    chrom = chrom.strip()
    if chrom.lower().startswith("chr"):
        return chrom[3:]
    return chrom

with open(INFILE, newline="", encoding="utf-8") as f, open(OUTFILE, "w", encoding="utf-8") as out:
    reader = csv.DictReader(f)

    # DEBUG: uncomment if you want to inspect headers
    # print(reader.fieldnames)

    for row in reader:
        chrom = strip_chr(row[COL_CHR])
        pos = row[COL_POS].strip()
        strand = row[COL_STRAND].strip()
        gene = row[COL_GENE].strip() or "NA"

        vep_id = f"{gene}_{pos}"

        out.write(
            f"{chrom}\t{pos}\t{pos}\t{ALLELE}\t{strand}\t{vep_id}\n"
        )

print(f"VEP input written to {OUTFILE}")

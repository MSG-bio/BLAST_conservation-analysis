from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML
import os
import csv 
# 1st: Read the FASTA file
record = SeqIO.read( "CADM3_AS1.fasta" , "fasta")
print(f"Sequence loaded: {record.id}")
print(f"Length: {len(record.seq)} nucleotides")

if os.path.exists("CADM3_AS1_results.xml"):
    print("XML already exists, skipping BLAST...")
else:

    # 2nd: Send to NCBI
    print("\nRunning BLAST ... this will take 1-2  minutes, be patient.")
    result_handle = NCBIWWW.qblast("blastn", "nt" , record.seq)

    # 3rd: Save raw XML
    with open("CADM3_AS1_results.xml", "w") as f:
        f.write(result_handle.read())
    print("Results saved to CADM3_AS1_results.xml")

# 4th: Parse and display
with open("CADM3_AS1_results.xml") as f:
    blast_record = NCBIXML.read(f)

print(f"\nTop 10 hits from {record.id}: \n")
print(f"{'Hit' : <5} {'Accession' : <15} {'E-value' : <12} {'% Identity': <12} {'organism'}")
print("-" *80)

with open("CADM3_AS1_results.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["Hit", "Accession", "E-value", "% Identity", "Organism"])
    for i, hit in enumerate(blast_record.alignments[:10]):
        hsp = hit.hsps[0]
        identity = (hsp.identities / hsp.align_length) * 100
        accession = hit.accession
        last_chunk = hit.title.split("|")[-1]
        clean = last_chunk.strip()
        clean = clean.replace("PREDICTED: ", "")
        organism = " ".join(clean.split()[:2])
        evalue = hsp.expect
        print(f"{i+1:<5} {accession:<15} {evalue:<12.2e} {identity:<12.1f} {organism}")
        writer.writerow([i+1, accession, evalue, round(identity, 1), organism])


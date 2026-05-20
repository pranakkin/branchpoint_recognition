import gzip
import re
from collections import defaultdict
from Bio import SeqIO

GENOME_FILE = "/home/pakkine1/GRCh38.primary_assembly.genome.fa"
ANNOTATION_FILE = "/home/pakkine1/gencode.v49.primary_assembly.annotation.gtf.gz"
OUTPUT_FASTA = "/home/pakkine1/branchpoints_recognition/five_prime_sites.python.fa"

genome = SeqIO.to_dict(SeqIO.parse(GENOME_FILE, "fasta"))

transcripts = defaultdict(list)
attr_re = re.compile(r'transcript_id "([^"]+)"')
count = 0
with gzip.open(ANNOTATION_FILE, "rt") as fh:
    for line in fh:
        if not line or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) != 9 or parts[2] != "exon":
            continue
        chrom, source, feature, start, end, score, strand, frame, attrs = parts
        m = attr_re.search(attrs)
        if not m:
            continue
        tx_id = m.group(1)
        transcripts[tx_id].append((chrom, int(start), int(end), strand))
        count += 1
        if count % 100000 == 0:
            print(f"Loaded {count} exons...", flush=True)

print("Writing FASTA...", flush=True)
written = 0
skipped_coord = 0
with open(OUTPUT_FASTA, "w") as out:
    for tx_id, exons in transcripts.items():
        if len(exons) < 2:
            continue
        chrom = exons[0][0]
        strand = exons[0][3]
        chrom_seq = genome.get(chrom)
        if chrom_seq is None:
            continue
        # always sort by genomic position ascending
        exons_sorted = sorted(exons, key=lambda x: x[1])
        for i in range(len(exons_sorted) - 1):
            exon1 = exons_sorted[i]
            exon2 = exons_sorted[i + 1]
            if strand == "+":
                intron_start = exon1[2] + 1  # base after end of exon1
                intron_end = exon2[1] - 1    # base before start of exon2
            else:
                intron_start = exon1[2] + 1
                intron_end = exon2[1] - 1
            if intron_end <= intron_start:
                skipped_coord += 1
                continue
            if strand == "+":
                start_idx = intron_start - 1
                end_idx = start_idx + 20
                seq_20 = chrom_seq.seq[start_idx:end_idx].upper()
            else:
                # for minus strand, 5SS is at the END of the intron (genomically)
                end_idx = intron_end
                start_idx = end_idx - 20
                seq_genomic = chrom_seq.seq[start_idx:end_idx].upper()
                seq_20 = seq_genomic.reverse_complement()
            if len(seq_20) != 20:
                continue
            intron_idx = i + 1
            header = f"{tx_id}_intron{intron_idx}_5ss_{chrom}:{intron_start}-{intron_end}:{strand}"
            out.write(f">{header}\n{str(seq_20)}\n")
            written += 1
            if written % 100000 == 0:
                print(f"Wrote {written} sequences...", flush=True)

print(f"Done. Wrote {written} sequences to {OUTPUT_FASTA}", flush=True)
print(f"Skipped {skipped_coord} introns with invalid coordinates", flush=True)


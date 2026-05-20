import re
from collections import Counter

def mismatch_at_last_pos(md):
    md_clean = re.sub(r'\^[A-Z]+', '', md)
    return bool(re.search(r'[ACGT]0*$', md_clean))

read_to_5ss = {}
with open("single_ss_alignments_filtered.txt") as f:
    for line in f:
        parts = line.strip().split()
        read_to_5ss[parts[0]] = parts[1]

positions = []
nm_values = []
pos_len_pairs = []

with open("same_gene_hits.txt") as f:
    for line in f:
        parts = line.strip().split()
        seq = parts[9]
        pos_in_3ss = int(parts[3])
        bp_pos = pos_in_3ss + len(seq) - 1
        nm = ""
        md = ""
        for field in parts:
            if field.startswith("NM:i:"): nm = field[5:]
            if field.startswith("MD:Z:"): md = field[5:]
        positions.append(bp_pos)
        nm_values.append(int(nm) if nm else 0)
        pos_len_pairs.append((pos_in_3ss, len(seq), bp_pos, nm, md))

print("Branchpoint position distribution:")
for pos, cnt in sorted(Counter(positions).most_common(20)):
    print(f"  pos {pos}: {cnt} reads")

print()
print("NM distribution:")
for nm, cnt in sorted(Counter(nm_values).items()):
    print(f"  NM={nm}: {cnt} reads")

print()
print("Sample of pos/len/bp_pos:")
for pos, seqlen, bp, nm, md in pos_len_pairs[:20]:
    print(f"  align_pos:{pos} seq_len:{seqlen} bp_pos:{bp} NM:{nm} MD:{md}")

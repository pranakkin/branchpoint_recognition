import re

def mismatch_at_last_pos(md):
    md_clean = re.sub(r'\^[A-Z]+', '', md)
    return bool(re.search(r'[ACGT]0*$', md_clean))

read_to_5ss = {}
with open("single_ss_alignments_filtered.txt") as f:
    for line in f:
        parts = line.strip().split()
        read_name = parts[0]
        coord = parts[1]
        read_to_5ss[read_name] = coord

trim_pos = {}
with open("read_trim_positions.txt") as f:
    for line in f:
        parts = line.strip().split()
        trim_pos[parts[0]] = int(parts[1])

import re
from collections import Counter

def mismatch_near_end(md, seq_len, window=10):
    md_clean = re.sub(r'\^[A-Z]+', '', md)
    pos = 0
    mismatch_positions = []
    i = 0
    while i < len(md_clean):
        if md_clean[i].isdigit():
            j = i
            while j < len(md_clean) and md_clean[j].isdigit():
                j += 1
            pos += int(md_clean[i:j])
            i = j
        elif md_clean[i].isalpha():
            mismatch_positions.append(pos)
            pos += 1
            i += 1
        else:
            i += 1
    return any(p >= seq_len - window for p in mismatch_positions)

read_to_5ss = {}
with open("single_ss_alignments_filtered.txt") as f:
    for line in f:
        parts = line.strip().split()
        read_to_5ss[parts[0]] = parts[1]

trim_pos = {}
with open("read_trim_positions.txt") as f:
    for line in f:
        parts = line.strip().split()
        trim_pos[parts[0]] = int(parts[1])

results = []
bp_results = []

with open("same_gene_hits.txt") as f:
    for line in f:
        parts = line.strip().split()
        read_name = parts[0]
        ref_3ss = parts[2]
        pos_in_3ss = int(parts[3])
        seq = parts[9]
        read_len = len(seq)
        bp_position_in_3ss = pos_in_3ss + read_len - 1
        nm = ""
        md = ""
        for field in parts:
            if field.startswith("NM:i:"): nm = field[5:]
            if field.startswith("MD:Z:"): md = field[5:]
        ss_coord = read_to_5ss.get(read_name, "unknown")
        has_bp_mismatch = nm != "" and int(nm) > 0 and mismatch_near_end(md, read_len, window=10)
        results.append((read_name, ss_coord, ref_3ss, bp_position_in_3ss, md, nm, has_bp_mismatch))
        if has_bp_mismatch:
            bp_results.append((ss_coord, ref_3ss, bp_position_in_3ss))

print(f"Total candidate branchpoints: {len(results)}")
print(f"With mismatch near end (true branchpoints): {len(bp_results)}")
print(f"Unique 5SS-branchpoint pairs: {len(set(bp_results))}")
print()
print("Top introns with branchpoints:")
for (ss, ref, pos), count in Counter(bp_results).most_common(10):
    print(f"  {ss} -> {ref} bp_pos:{pos} hits:{count}")

import re
from collections import Counter, defaultdict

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

def only_end_mismatch(md, seq_len, window=10):
    """Check mismatch is ONLY near end, no other mismatches or indels elsewhere."""
    if '^' in md:
        return False  # has indel
    md_clean = md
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
    if not mismatch_positions:
        return False
    # all mismatches must be within window of end
    return all(p >= seq_len - window for p in mismatch_positions)

read_to_5ss = {}
with open("single_ss_alignments_filtered.txt") as f:
    for line in f:
        parts = line.strip().split()
        read_to_5ss[parts[0]] = parts[1]

# collect all hits per 5SS-BP pair
pair_hits = defaultdict(list)  # (ss_coord, ref_3ss, bp_pos) -> list of (has_bp_mm, is_clean)

with open("same_gene_hits.txt") as f:
    for line in f:
        parts = line.strip().split()
        read_name = parts[0]
        ref_3ss = parts[2]
        pos_in_3ss = int(parts[3])
        seq = parts[9]
        read_len = len(seq)
        bp_pos = pos_in_3ss + read_len - 1
        nm = ""
        md = ""
        for field in parts:
            if field.startswith("NM:i:"): nm = field[5:]
            if field.startswith("MD:Z:"): md = field[5:]
        ss_coord = read_to_5ss.get(read_name, "unknown")
        has_bp_mm = nm != "" and int(nm) > 0 and mismatch_near_end(md, read_len)
        is_clean = only_end_mismatch(md, read_len)
        pair_hits[(ss_coord, ref_3ss, bp_pos)].append((has_bp_mm, is_clean))

low = []
moderate = []

for (ss, ref, bp), hits in pair_hits.items():
    total = len(hits)
    bp_mm_hits = sum(1 for h, c in hits if h)
    clean_bp_hits = sum(1 for h, c in hits if h and c)
    
    if bp_mm_hits == 0:
        continue
    pct_bp_mm = bp_mm_hits / total
    pct_clean = clean_bp_hits / total

    if pct_bp_mm >= 0.05:
        low.append((ss, ref, bp, total, bp_mm_hits, clean_bp_hits))
        if pct_clean >= 0.05:
            moderate.append((ss, ref, bp, total, bp_mm_hits, clean_bp_hits))

print(f"Low confidence branchpoints: {len(low)}")
print(f"Moderate confidence branchpoints: {len(moderate)}")
print()
print("Low confidence pairs:")
for ss, ref, bp, total, mm, clean in low:
    print(f"  {ss} -> bp_pos:{bp} total_hits:{total} bp_mm_hits:{mm} clean_hits:{clean}")

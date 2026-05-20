trim_pos = {}
with open("read_trim_positions.txt") as f:
    for line in f:
        parts = line.strip().split()
        read_name, pos = parts[0], int(parts[1])
        trim_pos[read_name] = pos

print(f"Loaded {len(trim_pos)} trim positions")

written = 0
with open("unaligned_reads.fa") as f, open("trimmed_reads.fa", "w") as out:
    name = None
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]  # take only the part before the space
        else:
            if name in trim_pos:
                pos = trim_pos[name]
                trimmed = line[:pos - 1]
                if len(trimmed) >= 20:
                    out.write(f">{name}\n{trimmed}\n")
                    written += 1

print(f"Wrote {written} trimmed reads")


read_to_5ss = {}
with open("single_ss_alignments_filtered.txt") as f:
    for line in f:
        parts = line.strip().split()
        read_name = parts[0]
        coord = parts[1]  # format: chr1:11212-12009:+  or chr1:11212-12009:-
        chrom = coord.split(":")[0]
        coords = coord.split(":")[1]
        start = int(coords.split("-")[0]) - 1  # convert to 0-based
        end = int(coords.split("-")[1])
        read_to_5ss[read_name] = (chrom, start, end)

print(f"Loaded 5SS for {len(read_to_5ss)} reads")

written = 0
with open("inverted_ali.txt") as f, open("same_gene_hits.txt", "w") as out:
    for line in f:
        parts = line.strip().split()
        read_name = parts[0]
        ref_3ss = parts[2].replace("_3ss", "")
        chrom_3 = ref_3ss.split(":")[0]
        coords_3 = ref_3ss.split(":")[1]
        start_3 = int(coords_3.split("-")[0])
        end_3 = int(coords_3.split("-")[1])
        if read_name in read_to_5ss:
            chrom_5, start_5, end_5 = read_to_5ss[read_name]
            if chrom_3 == chrom_5 and start_3 == start_5 and end_3 == end_5:
                out.write(line)
                written += 1

print(f"Same intron hits: {written}")

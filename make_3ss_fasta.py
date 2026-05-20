written = 0
with open("introns.fa") as f, open("three_prime_sites.fa", "w") as out:
    name = None
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
        else:
            last250 = line[-250:]
            if len(last250) >= 20:
                out.write(f">{name}_3ss\n{last250}\n")
                written += 1

print(f"Wrote {written} 3prime site sequences")

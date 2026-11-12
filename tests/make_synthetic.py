"""Synthetic test reads: a random diploid genome with telomeres, a mitogenome and a
contaminant genome, sampled with ~0.7 % errors.

Usage: make_synthetic.py out.fastq mitogenome.fa contaminant.fa
"""
import random
import sys

random.seed(1)
G = 600_000
hap1 = [random.choice("ACGT") for _ in range(G)]
hap2 = hap1[:]
for i in random.sample(range(G), G // 300):
    hap2[i] = random.choice([b for b in "ACGT" if b != hap1[i]])
haps = ["CCCTAA" * 500 + "".join(h) + "TTAGGG" * 500 for h in (hap1, hap2)]


def fasta(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


mito = fasta(sys.argv[2])
mito = mito + mito                       # reads span the circular junction
contaminant = fasta(sys.argv[3])
pool = haps * 10 + [mito] * 2 + [contaminant]
comp = str.maketrans("ACGT", "TGCA")
n = total = 0
with open(sys.argv[1], "w") as fq:
    while total < 50 * G:
        h = random.choice(pool)
        length = min(len(h), int(random.lognormvariate(9.4, 0.5)))
        if length < 2000:
            continue
        s = random.randrange(0, len(h) - length + 1)
        out = []
        for b in h[s:s + length]:
            r = random.random()
            if r < 0.003:
                out.append(random.choice("ACGT"))
            elif r < 0.005:
                continue
            elif r < 0.007:
                out += [b, random.choice("ACGT")]
            else:
                out.append(b)
        seq = "".join(out)
        if random.random() < 0.5:
            seq = seq.translate(comp)[::-1]
        n += 1
        total += length
        fq.write(f"@read{n}\n{seq}\n+\n{'5' * len(seq)}\n")
print(n, total)

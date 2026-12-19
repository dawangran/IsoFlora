"""Write a tiny, reproducible C4 test sample using only the standard library.

Eight reads in two shards represent six gene molecules across two barcodes.
One molecule comes from a single-exon gene. The other five support two
distinct splice chains of the same gene.
"""

import argparse
import gzip
from pathlib import Path
import random


LEFT, RIGHT = "ACGTACGTAA", "TGCATGCACC"
CELLS = {"alpha": LEFT + RIGHT, "beta": RIGHT + LEFT}
U1, U2, U3 = "AACCGGTTAC", "ATGCAGTCAC", "CCAGTTAGCA"

# Half-open coordinates. T2 skips the middle exon of T1.
TRANSCRIPTS = {
    "T1": ("G1", [(200, 500), (900, 1100), (1500, 1800)]),
    "T2": ("G1", [(200, 500), (1500, 1800)]),
    "T3": ("G2", [(2500, 3100)]),
}
SHARDS = (
    [("alpha", U1, "T1"), ("alpha", U2, "T2"), ("beta", U1, "T1"), ("beta", U1, "T3")],
    # First and last repeat molecules from the other shard with distinct read IDs.
    [("alpha", U1, "T1"), ("alpha", U3, "T1"), ("beta", U2, "T2"), ("beta", U1, "T3")],
)


def generate(folder: Path) -> None:
    rng = random.Random(20261013)
    bases = [rng.choice("ACGT") for _ in range(3500)]
    for left, right in ((500, 900), (1100, 1500)):
        bases[left - 3:left + 6] = "CAGGTAAGT"
        bases[right - 6:right + 1] = "TTTCAGG"
    bases[200] = bases[2500] = "C"
    genome = "".join(bases)

    folder.mkdir(parents=True, exist_ok=False)
    with (folder / "reference.fa").open("w", encoding="ascii") as fasta:
        fasta.write(">synthetic_chr\n")
        for i in range(0, len(genome), 80):
            fasta.write(genome[i:i + 80] + "\n")
    sequences = {}
    with (folder / "genes.gtf").open("w", encoding="ascii") as gtf:
        for tx, (gene, exons) in TRANSCRIPTS.items():
            sequences[tx] = "".join(genome[start:end] for start, end in exons)
            for start, end in exons:
                gtf.write(f"synthetic_chr\tdemo\texon\t{start + 1}\t{end}\t.\t+\t.\t"
                          f'gene_id "{gene}"; transcript_id "{tx}"; gene_name "Demo{gene}";\n')
    (folder / "whitelist.txt").write_text(f"{LEFT}\n{RIGHT}\n", encoding="ascii")
    (folder / "valid.cell.tsv").write_text(
        "".join(f"{cb}\t{label}\n" for label, cb in CELLS.items()), encoding="ascii"
    )

    for shard, rows in enumerate(SHARDS, 1):
        records = []
        for n, (cell, umi, tx) in enumerate(rows, 1):
            cb = CELLS[cell]
            read = ("CGACATGGCTACGATCCGACTTTCTGCG" + cb[:10] + "CCTTCC" + cb[10:]
                    + "CGATG" + umi + "T" * 11 + sequences[tx] + "CCCCTCTGCGTTGATACCACTGCTT")
            records.append(f"@demo_{shard}_{n}\n{read}\n+\n{'I' * len(read)}\n")
        compressed = gzip.compress("".join(records).encode("ascii"), mtime=0)
        (folder / f"reads{shard}.fastq.gz").write_bytes(compressed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="New input directory")
    args = parser.parse_args()
    if args.folder.exists():
        parser.error(f"Choose a new directory. {args.folder} already exists.")
    generate(args.folder)
    print(args.folder)

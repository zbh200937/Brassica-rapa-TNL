"""Map parental 31-mers to both strands of curated ECD04 coding sequences."""

from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import reverse_complement

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/06_resistance"
OUT = ROOT / "output/06_resistance"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    words = (DATA / "plot_inputs/CRa600_kmers.txt").read_text().strip().splitlines()
    selected = pd.read_csv(DATA / "tables/12j.tsv", sep="\t")
    records = []
    coding = {
        r.id.split("__", 1)[-1]: str(r.seq).upper()
        for r in SeqIO.parse(ROOT / "data/shared/catalog/family_CDS.fa", "fasta")
        if r.id.startswith("ECD04__")
    }
    for row in selected.itertuples():
        kmer = words[row.panel_index_0based].split()[0]
        assert kmer == row.marker_31nt or reverse_complement(kmer) == row.marker_31nt
        hits = sorted(
            gid for gid, seq in coding.items() if kmer in seq or reverse_complement(kmer) in seq
        )
        records.append((row.panel_index_0based, ",".join(hits), len(hits)))
    pd.DataFrame(records, columns=["index", "genes", "n"]).to_csv(
        OUT / "specificity.tsv", sep="\t", index=False
    )


if __name__ == "__main__":
    main()

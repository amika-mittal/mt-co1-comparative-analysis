"""
Human–Chimpanzee mitochondrial COI DNA comparison.
Keep human_COI.fasta and chimpanzee_COI.fasta in this script's folder.
Install: py -m pip install biopython matplotlib
"""
from pathlib import Path
from Bio import SeqIO
from Bio.Align import PairwiseAligner
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
HUMAN_FILE = HERE / "human_COI.fasta"
CHIMP_FILE = HERE / "chimpanzee_COI.fasta"
GRAPH_FILE = HERE / "GC_Content_Comparison.png"
VALID_BASES = set("ATGC")


def read_fasta(path):
    if not path.exists():
        raise FileNotFoundError(f"Missing {path.name}. Put it beside this script.")
    records = list(SeqIO.parse(str(path), "fasta"))
    if len(records) != 1:
        raise ValueError(f"{path.name} must contain exactly one FASTA record.")
    record = records[0]
    seq = str(record.seq).upper()
    invalid = sorted(set(seq) - VALID_BASES)
    if not seq or invalid:
        raise ValueError(f"Invalid or empty DNA sequence in {path.name}: {invalid}")
    return record.id, seq


def analyse(label, seq):
    length = len(seq)
    counts = {base: seq.count(base) for base in "ATGC"}
    gc = 100 * (counts["G"] + counts["C"]) / length
    print(f"\n{'=' * 54}\n{label.upper()} DNA ANALYSIS\n{'=' * 54}")
    print(f"Sequence length: {length:,} bp")
    print("Nucleotide analysis:")
    for base in "ATGC":
        print(f"{base} count: {counts[base]:,} | Percentage: {100*counts[base]/length:.2f}%")
    print(f"GC content: {gc:.2f}%")
    return {"label": label, "length": length, "counts": counts, "gc": gc}


def gapped_strings(alignment, seq_a, seq_b):
    """Build aligned strings using the coordinate blocks returned by Biopython."""
    a_out, b_out = [], []
    coords = alignment.coordinates
    for i in range(coords.shape[1] - 1):
        a0, a1 = int(coords[0, i]), int(coords[0, i + 1])
        b0, b1 = int(coords[1, i]), int(coords[1, i + 1])
        a_piece, b_piece = seq_a[a0:a1], seq_b[b0:b1]
        da, db = a1 - a0, b1 - b0
        if da and db:
            a_out.append(a_piece)
            b_out.append(b_piece)
        elif da:
            a_out.append(a_piece)
            b_out.append("-" * da)
        elif db:
            a_out.append("-" * db)
            b_out.append(b_piece)
    return "".join(a_out), "".join(b_out)


def compare(seq_a, seq_b):
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5

    best = aligner.align(seq_a, seq_b)[0]
    aligned_a, aligned_b = gapped_strings(best, seq_a, seq_b)
    length = len(aligned_a)
    matches = sum(a == b and a != "-" for a, b in zip(aligned_a, aligned_b))
    identity = 100 * matches / length if length else 0

    print(f"\n{'=' * 54}\nDNA SEQUENCE COMPARISON\n{'=' * 54}")
    print(f"Alignment score: {best.score:.1f}")
    print(f"Matching bases: {matches:,}")
    print(f"Alignment length: {length:,} columns")
    print(f"Sequence identity: {identity:.2f}%")
    return identity


def plot_gc(human, chimp):
    labels = [human["label"], chimp["label"]]
    values = [human["gc"], chimp["gc"]]
    fig, ax = plt.subplots(figsize=(8, 5))
    bars = ax.bar(labels, values, width=0.6)
    ax.set(title="GC Content Comparison", xlabel="Species", ylabel="GC Content (%)")
    ax.set_ylim(0, 100)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)
    for bar, value in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width()/2, value + 1,
                f"{value:.2f}%", ha="center", va="bottom")
    fig.tight_layout()
    fig.savefig(GRAPH_FILE, dpi=300, bbox_inches="tight")
    print(f"Graph saved as {GRAPH_FILE.name}")
    plt.show()


def main():
    human_id, human_seq = read_fasta(HUMAN_FILE)
    chimp_id, chimp_seq = read_fasta(CHIMP_FILE)
    print("=" * 54)
    print("HUMAN–CHIMPANZEE COI DNA SEQUENCE STUDY")
    print("=" * 54)
    print(f"Human sequence ID: {human_id}")
    print(f"Chimpanzee sequence ID: {chimp_id}")

    human = analyse("Human", human_seq)
    chimp = analyse("Chimpanzee", chimp_seq)
    compare(human_seq, chimp_seq)

    print(f"\n{'=' * 54}\nFINAL DATA VALIDATION\n{'=' * 54}")
    print(f"Human sequence length equals nucleotide total: {human['length'] == sum(human['counts'].values())}")
    print(f"Chimpanzee sequence length equals nucleotide total: {chimp['length'] == sum(chimp['counts'].values())}")
    plot_gc(human, chimp)


if __name__ == "__main__":
    main()

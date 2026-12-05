
import pandas as pd
import math
from pathlib import Path
from collections import Counter
from datetime import datetime

BASE_FOLDER = Path(__file__).resolve().parent.parent
DATA_FOLDER = BASE_FOLDER / "data"
OUTPUT_FOLDER = BASE_FOLDER / "outputs"

MATCH_SCORE = 2
MISMATCH_SCORE = -1
GAP_SCORE = -2


def substitution_score(a, b):
    return MATCH_SCORE if a == b else MISMATCH_SCORE


def align_profile(profile, sequence):
    rows = len(profile[0])
    cols = len(sequence)

    dp = [[0] * (cols + 1) for _ in range(rows + 1)]
    traceback = [[None] * (cols + 1) for _ in range(rows + 1)]

    for i in range(1, rows + 1):
        dp[i][0] = i * GAP_SCORE
        traceback[i][0] = "U"

    for j in range(1, cols + 1):
        dp[0][j] = j * GAP_SCORE
        traceback[0][j] = "L"

    for i in range(1, rows + 1):
        profile_column = [aligned[i - 1] for aligned in profile]
        non_gap = [aa for aa in profile_column if aa != "-"]

        for j in range(1, cols + 1):
            residue = sequence[j - 1]

            if non_gap:
                match_value = sum(
                    substitution_score(aa, residue)
                    for aa in non_gap
                ) / len(non_gap)
            else:
                match_value = GAP_SCORE

            diagonal = dp[i - 1][j - 1] + match_value
            up = dp[i - 1][j] + GAP_SCORE
            left = dp[i][j - 1] + GAP_SCORE

            best = max(diagonal, up, left)
            dp[i][j] = best

            if best == diagonal:
                traceback[i][j] = "D"
            elif best == up:
                traceback[i][j] = "U"
            else:
                traceback[i][j] = "L"

    i, j = rows, cols
    operations = []

    while i > 0 or j > 0:
        direction = traceback[i][j]

        if direction == "D":
            operations.append("D")
            i -= 1
            j -= 1
        elif direction == "U":
            operations.append("U")
            i -= 1
        elif direction == "L":
            operations.append("L")
            j -= 1

    operations.reverse()

    new_profile = [""] * len(profile)
    new_sequence = ""
    old_position = 0
    new_position = 0

    for operation in operations:
        if operation == "D":
            for index, aligned in enumerate(profile):
                new_profile[index] += aligned[old_position]

            new_sequence += sequence[new_position]
            old_position += 1
            new_position += 1

        elif operation == "U":
            for index, aligned in enumerate(profile):
                new_profile[index] += aligned[old_position]

            new_sequence += "-"
            old_position += 1

        elif operation == "L":
            for index in range(len(profile)):
                new_profile[index] += "-"

            new_sequence += sequence[new_position]
            new_position += 1

    new_profile.append(new_sequence)
    return new_profile


def build_msa(sequences):
    if not sequences:
        return []

    if len(sequences) == 1:
        return sequences.copy()

    alignment = [sequences[0]]

    for sequence in sequences[1:]:
        alignment = align_profile(alignment, sequence)

    return alignment


def sp_score(alignment):
    total_score = 0

    for column in zip(*alignment):
        for i in range(len(column)):
            for j in range(i + 1, len(column)):
                a, b = column[i], column[j]

                if a == "-" and b == "-":
                    continue
                elif a == "-" or b == "-":
                    total_score += GAP_SCORE
                else:
                    total_score += substitution_score(a, b)

    return total_score


def column_entropy(column):
    residues = [aa for aa in column if aa != "-"]

    if not residues:
        return 0.0

    counts = Counter(residues)
    total = len(residues)
    entropy = 0.0

    for count in counts.values():
        probability = count / total
        entropy -= probability * math.log2(probability)

    return entropy


def conservation_score(alignment):
    if not alignment:
        return 0.0

    number_of_sequences = len(alignment)
    maximum_entropy = math.log2(20)
    scores = []

    for column in zip(*alignment):
        gap_fraction = column.count("-") / number_of_sequences

        if gap_fraction <= 0.5:
            entropy = column_entropy(column)
            scores.append(maximum_entropy - entropy)

    if not scores:
        return 0.0

    return sum(scores) / len(scores)


def main():
    OUTPUT_FOLDER.mkdir(parents=True, exist_ok=True)

    input_files = sorted(
        DATA_FOLDER.glob("RAD51_all_family_sequences_*.csv")
    )

    if not input_files:
        raise FileNotFoundError(
            "Family sequence CSV not found. "
            "Run retrieve_family_sequences.py first."
        )

    data = pd.read_csv(input_files[-1])

    required_columns = ["gene_name", "species", "sequence"]

    for column in required_columns:
        if column not in data.columns:
            raise ValueError(f"Missing CSV column: {column}")

    metrics = []
    fasta_records = []

    print("Starting multiple sequence alignment...\n")

    for index, (gene, family) in enumerate(
        data.groupby("gene_name", sort=False), start=1
    ):
        family = family.dropna(subset=["sequence"])
        sequences = family["sequence"].astype(str).tolist()

        print(
            f"{index}/21: Aligning {gene} "
            f"({len(sequences)} sequences)"
        )

        alignment = build_msa(sequences)

        if len(set(map(len, alignment))) > 1:
            raise ValueError(f"Alignment length mismatch in {gene}")

        score = sp_score(alignment)
        conservation = conservation_score(alignment)

        metrics.append({
            "gene_name": gene,
            "number_of_sequences": len(alignment),
            "alignment_length": len(alignment[0]),
            "sum_of_pairs_score": score,
            "conservation_score": conservation
        })

        for species, aligned_sequence in zip(
            family["species"].tolist(), alignment
        ):
            fasta_records.append(
                f">{gene}|{species}\n{aligned_sequence}"
            )

    date = datetime.now().strftime("%Y-%m-%d")

    alignment_file = OUTPUT_FOLDER / (
        f"RAD51_family_alignments_{date}.fasta"
    )

    metrics_file = OUTPUT_FOLDER / (
        f"RAD51_alignment_metrics_{date}.csv"
    )

    with open(alignment_file, "w", encoding="utf-8") as file:
        file.write("\n".join(fasta_records) + "\n")

    metrics_data = pd.DataFrame(metrics)
    metrics_data.to_csv(metrics_file, index=False)

    print("\n--------------------------------")
    print("ALIGNMENT COMPLETED")
    print("--------------------------------")
    print(f"Families aligned: {len(metrics_data)}")
    print(f"Total sequences: {len(fasta_records)}")
    print(f"\nAlignment file: {alignment_file}")
    print(f"Metrics file: {metrics_file}")
    print("\nAlignment metrics:")
    print(metrics_data.to_string(index=False))

    test_alignment = ["GA-TT", "GACTT", "GA-TA"]

    print("\nFunction verification:")
    print(f"SP score test (expected 14): {sp_score(test_alignment)}")
    print(
        "Entropy test (expected 1.5): "
        f"{column_entropy(['K', 'K', 'V', 'E'])}"
    )


if __name__ == "__main__":
    main()
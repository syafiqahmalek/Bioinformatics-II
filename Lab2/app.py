
import streamlit as st
import pandas as pd
from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis


# ============================================================
# LAB 1: PROTEIN RETRIEVAL AND BASIC PROTEIN ANALYSIS
# ============================================================

Entrez.email = "syafiqah-05@graduate.utm.my"


def retrieve_data(protein_id):
    """Retrieve protein sequence data from NCBI."""

    handle = Entrez.efetch(
        db="protein",
        id=protein_id,
        rettype="fasta",
        retmode="text"
    )

    try:
        record = SeqIO.read(handle, "fasta")
    finally:
        handle.close()

    return record


def get_basic_analysis(sequence):
    """Perform basic protein sequence analysis."""

    analysis = ProteinAnalysis(str(sequence))

    length = len(sequence)
    composition = analysis.count_amino_acids()
    molecular_weight = analysis.molecular_weight()
    isoelectric_point = analysis.isoelectric_point()

    return length, composition, molecular_weight, isoelectric_point


# ============================================================
# LAB 2: PAIRWISE SEQUENCE ALIGNMENT
# ============================================================


def global_alignment(seq1, seq2, match_score, mismatch_score, gap_penalty):
    """
    Needleman-Wunsch algorithm for global sequence alignment.

    Aligns both sequences from beginning to end.
    """

    rows = len(seq1) + 1
    cols = len(seq2) + 1

    # Create scoring matrix
    matrix = [[0 for _ in range(cols)] for _ in range(rows)]

    # Store directions for traceback
    traceback = [["" for _ in range(cols)] for _ in range(rows)]

    # Initialize first column
    for i in range(1, rows):
        matrix[i][0] = i * gap_penalty
        traceback[i][0] = "↑"

    # Initialize first row
    for j in range(1, cols):
        matrix[0][j] = j * gap_penalty
        traceback[0][j] = "←"

    # Fill scoring matrix
    for i in range(1, rows):
        for j in range(1, cols):

            if seq1[i - 1] == seq2[j - 1]:
                diagonal_score = matrix[i - 1][j - 1] + match_score
            else:
                diagonal_score = matrix[i - 1][j - 1] + mismatch_score

            up_score = matrix[i - 1][j] + gap_penalty
            left_score = matrix[i][j - 1] + gap_penalty

            best_score = max(
                diagonal_score,
                up_score,
                left_score
            )

            matrix[i][j] = best_score

            # Priority: diagonal, up, then left
            if best_score == diagonal_score:
                traceback[i][j] = "↖"
            elif best_score == up_score:
                traceback[i][j] = "↑"
            else:
                traceback[i][j] = "←"

    # Traceback from bottom-right corner
    i = len(seq1)
    j = len(seq2)

    aligned_seq1 = []
    aligned_seq2 = []
    path = [(i, j)]

    while i > 0 or j > 0:

        direction = traceback[i][j]

        if direction == "↖":
            aligned_seq1.append(seq1[i - 1])
            aligned_seq2.append(seq2[j - 1])
            i -= 1
            j -= 1

        elif direction == "↑":
            aligned_seq1.append(seq1[i - 1])
            aligned_seq2.append("-")
            i -= 1

        elif direction == "←":
            aligned_seq1.append("-")
            aligned_seq2.append(seq2[j - 1])
            j -= 1

        path.append((i, j))

    aligned_seq1.reverse()
    aligned_seq2.reverse()

    return (
        matrix[len(seq1)][len(seq2)],
        "".join(aligned_seq1),
        "".join(aligned_seq2),
        matrix,
        traceback,
        path
    )


def local_alignment(seq1, seq2, match_score, mismatch_score, gap_penalty):
    """
    Smith-Waterman algorithm for local sequence alignment.
    Finds the highest-scoring matching region.
    """

    rows = len(seq1) + 1
    cols = len(seq2) + 1

    # Create scoring matrix
    matrix = [[0 for _ in range(cols)] for _ in range(rows)]

    # Store directions for traceback
    traceback = [["" for _ in range(cols)] for _ in range(rows)]

    best_score = 0
    best_position = (0, 0)

    # Fill scoring matrix
    for i in range(1, rows):
        for j in range(1, cols):

            if seq1[i - 1] == seq2[j - 1]:
                diagonal_score = matrix[i - 1][j - 1] + match_score
            else:
                diagonal_score = matrix[i - 1][j - 1] + mismatch_score

            up_score = matrix[i - 1][j] + gap_penalty
            left_score = matrix[i][j - 1] + gap_penalty

            # Local alignment allows a minimum score of zero
            current_score = max(
                0,
                diagonal_score,
                up_score,
                left_score
            )

            matrix[i][j] = current_score

            if current_score == 0:
                traceback[i][j] = ""

            elif current_score == diagonal_score:
                traceback[i][j] = "↖"

            elif current_score == up_score:
                traceback[i][j] = "↑"

            else:
                traceback[i][j] = "←"

            # Track the highest score
            if current_score > best_score:
                best_score = current_score
                best_position = (i, j)

    # Traceback starts at the highest-scoring cell
    i, j = best_position

    aligned_seq1 = []
    aligned_seq2 = []
    path = [(i, j)]

    while i > 0 and j > 0 and matrix[i][j] > 0:

        direction = traceback[i][j]

        if direction == "↖":
            aligned_seq1.append(seq1[i - 1])
            aligned_seq2.append(seq2[j - 1])
            i -= 1
            j -= 1

        elif direction == "↑":
            aligned_seq1.append(seq1[i - 1])
            aligned_seq2.append("-")
            i -= 1

        elif direction == "←":
            aligned_seq1.append("-")
            aligned_seq2.append(seq2[j - 1])
            j -= 1

        else:
            break

        path.append((i, j))

    aligned_seq1.reverse()
    aligned_seq2.reverse()

    return (
        best_score,
        "".join(aligned_seq1),
        "".join(aligned_seq2),
        matrix,
        traceback,
        path
    )


# ============================================================
# MATRIX DISPLAY AND BACKTRACE VISUALIZATION
# ============================================================


def display_alignment_matrix(seq1, seq2, matrix, path, title):
    """Display scoring matrix and highlight traceback path."""

    row_labels = ["-"] + list(seq1)
    col_labels = ["-"] + list(seq2)

    df = pd.DataFrame(
        matrix,
        index=row_labels,
        columns=col_labels
    )

    st.subheader(title)

    st.write(
        "Highlighted cells represent the backtrace path "
        "through the scoring matrix."
    )

    # Highlight cells belonging to traceback path
    path_set = set(path)

    def highlight_path(data):
        styles = pd.DataFrame(
            "",
            index=data.index,
            columns=data.columns
        )

        for i, row_label in enumerate(data.index):
            for j, col_label in enumerate(data.columns):

                if (i, j) in path_set:
                    styles.iloc[i, j] = (
                        "background-color: #A5D6A7; "
                        "color: black; font-weight: bold;"
                    )

        return styles

    styled_df = df.style.apply(
        highlight_path,
        axis=None
    )

    st.dataframe(
        styled_df,
        use_container_width=True
    )

    st.success(
        f"Green cells = Backtrace path ({len(path)} cells)"
    )

    # Display direction matrix
    direction_df = pd.DataFrame(
        [
            ["START" if i == 0 and j == 0 else
             ("↑" if i > 0 and j == 0 else
              ("←" if i == 0 and j > 0 else ""))
             for j in range(len(seq2) + 1)]
            for i in range(len(seq1) + 1)
        ],
        index=row_labels,
        columns=col_labels
    )

    st.subheader("Traceback Direction Matrix")

    st.write(
        "↖ Diagonal | ↑ Up | ← Left | Empty = Stop"
    )

    # Display actual directions calculated by the algorithm
    st.dataframe(
        pd.DataFrame(
            st.session_state["direction_matrix"],
            index=row_labels,
            columns=col_labels
        ),
        use_container_width=True
    )


# ============================================================
# STREAMLIT APPLICATION
# ============================================================

st.set_page_config(
    page_title="Bioinformatics Sequence Analysis",
    page_icon="🧬",
    layout="wide"
)

st.title("🧬 Bioinformatics Sequence Analysis")

st.write(
    "An integrated application for protein analysis "
    "and pairwise sequence alignment."
)


# Create two application tabs
tab1, tab2 = st.tabs([
    "🧪 Lab 1 - Protein Analysis",
    "🧬 Instruction 2 - Sequence Alignment"
])


# ============================================================
# TAB 1: LAB 1
# ============================================================

with tab1:

    st.header("Protein Retrieval and Basic Analysis")

    st.write(
        "Retrieve a protein sequence using its UniProt/NCBI "
        "protein accession ID and perform basic analysis."
    )

    protein_id = st.text_input(
        "Enter Protein ID",
        key="protein_id"
    )

    retrieve = st.button(
        "Retrieve Protein",
        key="retrieve_button"
    )

    if retrieve:

        if protein_id.strip() != "":

            try:
                record = retrieve_data(protein_id.strip())

                sequence = str(record.seq)

                length, composition, molecular_weight, isoelectric_point = (
                    get_basic_analysis(sequence)
                )

                # Save retrieved sequence for Lab 2
                st.session_state["retrieved_sequence"] = sequence

                st.success("Protein retrieved successfully!")

                st.subheader("Protein Information")

                st.write("**Name:**", record.name)
                st.write("**Description:**", record.description)

                st.subheader("Protein Sequence")

                st.code(sequence, language="text")

                st.subheader("Basic Protein Analysis")

                col1, col2, col3 = st.columns(3)

                with col1:
                    st.metric("Sequence Length", length)

                with col2:
                    st.metric(
                        "Molecular Weight",
                        f"{molecular_weight:.2f} Da"
                    )

                with col3:
                    st.metric(
                        "Isoelectric Point",
                        f"{isoelectric_point:.2f}"
                    )

                st.subheader("Amino Acid Composition")

                composition_df = pd.DataFrame(
                    composition.items(),
                    columns=["Amino Acid", "Count"]
                )

                st.dataframe(
                    composition_df,
                    use_container_width=True
                )

                st.info(
                    "Your retrieved protein sequence is available "
                    "to use as Sequence 1 in the alignment tab."
                )

            except Exception as error:
                st.error(
                    f"Unable to retrieve protein. "
                    f"Please check the ID and your internet connection. "
                    f"Details: {error}"
                )

        else:
            st.warning("Please enter a protein ID.")


# ============================================================
# TAB 2: LAB 2
# ============================================================

with tab2:

    st.header("Pairwise Sequence Alignment")

    st.write(
        "Compare two biological sequences using Global "
        "or Local alignment algorithms."
    )

    # Option to use Lab 1 retrieved sequence
    if "retrieved_sequence" in st.session_state:

        if st.button("Use Lab 1 Retrieved Sequence as Sequence 1"):

            st.session_state["alignment_seq1"] = (
                st.session_state["retrieved_sequence"]
            )

            st.rerun()

    # Input sequences
    st.subheader("1. Input Sequences")

    col1, col2 = st.columns(2)

    with col1:

        seq1 = st.text_area(
            "Sequence 1",
            height=120,
            placeholder="Enter your first sequence...",
            key="alignment_seq1"
        )

    with col2:

        seq2 = st.text_area(
            "Sequence 2",
            height=120,
            placeholder="Enter your second sequence...",
            key="alignment_seq2"
        )

    # Alignment method
    st.subheader("2. Alignment Method")

    alignment_method = st.radio(
        "Choose alignment type:",
        ["Global Alignment", "Local Alignment"],
        horizontal=True
    )

    # Scoring configuration
    st.subheader("3. Scoring Parameters")

    col1, col2, col3 = st.columns(3)

    with col1:
        match_score = st.number_input(
            "Match Score",
            value=2,
            step=1
        )

    with col2:
        mismatch_score = st.number_input(
            "Mismatch Score",
            value=-1,
            step=1
        )

    with col3:
        gap_penalty = st.number_input(
            "Gap Penalty",
            value=-2,
            step=1
        )

    st.caption(
        "Default scoring: Match = +2, Mismatch = -1, Gap = -2. "
        "You can change these values."
    )

    # Run alignment
    run_alignment = st.button(
        "Run Sequence Alignment",
        type="primary",
        use_container_width=True
    )

    if run_alignment:

        # Remove spaces and convert sequences to uppercase
        clean_seq1 = "".join(seq1.split()).upper()
        clean_seq2 = "".join(seq2.split()).upper()

        # Validate input
        if not clean_seq1 or not clean_seq2:

            st.warning("Please enter both sequences.")

        elif not clean_seq1.isalpha() or not clean_seq2.isalpha():

            st.error(
                "Sequences must contain letters only. "
                "Remove numbers and special characters."
            )

        else:

            # Select alignment algorithm
            if alignment_method == "Global Alignment":

                (
                    alignment_score,
                    aligned_seq1,
                    aligned_seq2,
                    score_matrix,
                    direction_matrix,
                    backtrace_path
                ) = global_alignment(
                    clean_seq1,
                    clean_seq2,
                    match_score,
                    mismatch_score,
                    gap_penalty
                )

            else:

                (
                    alignment_score,
                    aligned_seq1,
                    aligned_seq2,
                    score_matrix,
                    direction_matrix,
                    backtrace_path
                ) = local_alignment(
                    clean_seq1,
                    clean_seq2,
                    match_score,
                    mismatch_score,
                    gap_penalty
                )

            # Save direction matrix for visualization
            st.session_state["direction_matrix"] = direction_matrix

            st.divider()

            st.header("4. Alignment Results")

            st.subheader("Alignment Score")

            st.metric(
                "Final Alignment Score",
                alignment_score
            )

            st.subheader("Aligned Sequences")

            st.code(
                f"Sequence 1: {aligned_seq1}\n"
                f"Sequence 2: {aligned_seq2}",
                language="text"
            )

            if alignment_method == "Local Alignment" and alignment_score == 0:

                st.warning(
                    "No positive-scoring local alignment was found."
                )

            st.subheader("Alignment Information")

            st.write("**Method:**", alignment_method)
            st.write("**Match Score:**", match_score)
            st.write("**Mismatch Score:**", mismatch_score)
            st.write("**Gap Penalty:**", gap_penalty)

            st.divider()

            st.header("5. Scoring Matrix and Backtrace")

            display_alignment_matrix(
                clean_seq1,
                clean_seq2,
                score_matrix,
                backtrace_path,
                "Scoring Matrix"
            )

            st.success(
                "Sequence alignment completed successfully!"
            )

from io import StringIO
from Bio import SeqIO

import streamlit as st
import pandas as pd

from Bio.Align import PairwiseAligner, substitution_matrices


# ==========================================
# 1. Sequence Alphabets
# ==========================================

DNA_ALPHABET = set("ACGTRYSWKMBDHVN")

PROTEIN_ALPHABET = set("ACDEFGHIKLMNPQRSTVWY")


# ==========================================
# 2. Sequence Validation
# ==========================================

def validate_sequence(sequence, sequence_type):

    sequence = "".join(sequence.split()).upper()

    if not sequence:
        raise ValueError("Sequence cannot be empty.")

    if sequence_type == "DNA":

        invalid = set(sequence) - DNA_ALPHABET

    else:

        invalid = set(sequence) - PROTEIN_ALPHABET

    if invalid:
        raise ValueError(
            f"Invalid characters detected: {', '.join(sorted(invalid))}"
        )

    return sequence


# ==========================================
# 3. Calculate Alignment Statistics
# ==========================================

def calculate_alignment_statistics(alignment):

    coordinates = alignment.coordinates

    matches = 0
    mismatches = 0
    gaps = 0
    aligned_positions = 0

    for i in range(coordinates.shape[1] - 1):

        target_start = int(coordinates[0, i])
        target_end = int(coordinates[0, i + 1])

        query_start = int(coordinates[1, i])
        query_end = int(coordinates[1, i + 1])

        target_length = target_end - target_start
        query_length = query_end - query_start

        # Both sequences contain nucleotides/amino acids
        if target_length > 0 and query_length > 0:

            target_part = alignment.target[
                target_start:target_end
            ]

            query_part = alignment.query[
                query_start:query_end
            ]

            for a, b in zip(target_part, query_part):

                aligned_positions += 1

                if a == b:
                    matches += 1
                else:
                    mismatches += 1

        # Gap in query
        elif target_length > 0:

            gaps += target_length

        # Gap in target
        elif query_length > 0:

            gaps += query_length

    identity = (
        matches / aligned_positions * 100
        if aligned_positions > 0 else 0
    )

    total_columns = aligned_positions + gaps

    gap_percentage = (
        gaps / total_columns * 100
        if total_columns > 0 else 0
    )

    return {
        "Matches": matches,
        "Mismatches": mismatches,
        "Gaps": gaps,
        "Aligned Positions": aligned_positions,
        "Identity (%)": round(identity, 2),
        "Gap Percentage (%)": round(gap_percentage, 2),
        "Alignment Score": round(float(alignment.score), 2)
    }


# ==========================================
# 4. Create Alignment Engine
# ==========================================

def create_aligner(
    sequence_type,
    alignment_mode,
    match_score,
    mismatch_score,
    gap_open,
    gap_extend
):

    aligner = PairwiseAligner()

    aligner.mode = (
        "global" if alignment_mode == "Global" else "local"
    )

    if sequence_type == "DNA":

        aligner.match_score = match_score
        aligner.mismatch_score = mismatch_score

    else:

        aligner.substitution_matrix = (
            substitution_matrices.load("BLOSUM62")
        )

    aligner.open_gap_score = gap_open
    aligner.extend_gap_score = gap_extend

    return aligner


# ==========================================
# 5. Run Sequence Alignment
# ==========================================

def run_sequence_alignment(
    sequence1,
    sequence2,
    sequence_type,
    alignment_mode,
    match_score,
    mismatch_score,
    gap_open,
    gap_extend
):

    aligner = create_aligner(
        sequence_type,
        alignment_mode,
        match_score,
        mismatch_score,
        gap_open,
        gap_extend
    )

    alignments = aligner.align(sequence1, sequence2)

    if len(alignments) == 0:
        raise ValueError("No alignment was generated.")

    best_alignment = alignments[0]

    statistics = calculate_alignment_statistics(
        best_alignment
    )

    return best_alignment, statistics


# ==========================================
# 6. Streamlit Interface
# ==========================================

def render_sequence_alignment():

    st.title("Sequence Alignment")

    st.write(
        "Compare two DNA or Protein sequences "
        "using Global or Local Alignment."
    )

    st.divider()

    # --------------------------------------
    # Sequence Type
    # --------------------------------------

    st.subheader("1. Sequence Type")

    sequence_type = st.radio(
        "Choose sequence type:",
        ["DNA", "Protein"],
        horizontal=True,
        key="alignment_sequence_type"
    )

    # --------------------------------------
    # Alignment Mode
    # --------------------------------------

    st.subheader("2. Alignment Method")

    alignment_mode = st.selectbox(
        "Select alignment algorithm:",
        ["Global", "Local"],
        key="alignment_mode"
    )

    if alignment_mode == "Global":

        st.info(
            "Global Alignment: aligns both sequences "
            "from beginning to end."
        )

    else:

        st.info(
            "Local Alignment: identifies the best "
            "matching region between the sequences."
        )

    # --------------------------------------
    # Input Sequences
    # --------------------------------------

    st.subheader("3. Input Sequences")

    input_method = st.radio(
        "Choose input method:",
        ["Enter Manually", "Upload FASTA File"],
        horizontal=True,
        key="alignment_input_method"
    )

    sequence1_input = ""
    sequence2_input = ""

    if input_method == "Enter Manually":

        col1, col2 = st.columns(2)

        with col1:

            sequence1_input = st.text_area(
                "Sequence 1",
                height=180,
                placeholder="Enter first sequence...",
                key="alignment_sequence_1"
            )

        with col2:

            sequence2_input = st.text_area(
                "Sequence 2",
                height=180,
                placeholder="Enter second sequence...",
                key="alignment_sequence_2"
            )

    else:

        uploaded_file = st.file_uploader(
            "Upload FASTA File",
            type=["fasta", "fa", "fna", "fas"],
            key="alignment_fasta_uploader"
        )

        if uploaded_file is not None:

            try:

                fasta_text = uploaded_file.getvalue().decode(
                    "utf-8-sig"
                )

                records = list(
                    SeqIO.parse(
                        StringIO(fasta_text),
                        "fasta"
                    )
                )

                if not records:

                    st.error(
                        "No valid FASTA records found in the file."
                    )

                elif len(records) < 2:

                    st.warning(
                        "Please upload a FASTA file containing "
                        "at least two sequences."
                    )

                else:

                    st.success(
                        f"Successfully loaded {len(records)} FASTA records."
                    )

                    record_labels = [
                        f"{i + 1}. {record.id} "
                        f"({len(record.seq)} bp/aa)"
                        for i, record in enumerate(records)
                    ]

                    st.write("Select the two sequences to compare:")

                    col1, col2 = st.columns(2)

                    with col1:

                        sequence1_index = st.selectbox(
                            "Select Sequence 1:",
                            options=list(range(len(records))),
                            format_func=lambda i: record_labels[i],
                            key="alignment_fasta_sequence_1"
                        )

                    with col2:

                        sequence2_index = st.selectbox(
                            "Select Sequence 2:",
                            options=list(range(len(records))),
                            index=1,
                            format_func=lambda i: record_labels[i],
                            key="alignment_fasta_sequence_2"
                        )

                    sequence1_input = str(
                        records[sequence1_index].seq
                    )

                    sequence2_input = str(
                        records[sequence2_index].seq
                    )

                    st.info(
                        "Both selected sequences will be used "
                        "for alignment."
                    )

            except UnicodeDecodeError:

                st.error(
                    "Could not read the file. "
                    "Please upload a valid text-based FASTA file."
                )

            except Exception as e:

                st.error(f"FASTA file error: {e}")




   

    # --------------------------------------
    # Scoring Parameters
    # --------------------------------------

    st.subheader("4. Alignment Parameters")

    col1, col2 = st.columns(2)

    with col1:

        match_score = st.number_input(
            "Match Score (DNA)",
            value=2.0,
            step=0.5
        )

        gap_open = st.number_input(
            "Gap Opening Penalty",
            value=-5.0,
            step=0.5
        )

    with col2:

        mismatch_score = st.number_input(
            "Mismatch Score (DNA)",
            value=-1.0,
            step=0.5
        )

        gap_extend = st.number_input(
            "Gap Extension Penalty",
            value=-1.0,
            step=0.5
        )

    if sequence_type == "Protein":

        st.caption(
            "Protein alignment uses the BLOSUM62 "
            "substitution matrix. DNA match and mismatch "
            "scores are ignored."
        )

    st.divider()

    # --------------------------------------
    # Run Alignment
    # --------------------------------------

    if st.button(
        "Run Sequence Alignment",
        type="primary",
        use_container_width=True
    ):

        try:

            sequence1 = validate_sequence(
                sequence1_input,
                sequence_type
            )

            sequence2 = validate_sequence(
                sequence2_input,
                sequence_type
            )

            if (
                sequence_type == "DNA"
                and sequence1.replace("N", "") == ""
            ):
                raise ValueError(
                    "Sequence 1 must contain at least "
                    "one unambiguous DNA base."
                )

            if (
                sequence_type == "DNA"
                and sequence2.replace("N", "") == ""
            ):
                raise ValueError(
                    "Sequence 2 must contain at least "
                    "one unambiguous DNA base."
                )

            with st.spinner("Running sequence alignment..."):

                alignment, statistics = run_sequence_alignment(
                    sequence1,
                    sequence2,
                    sequence_type,
                    alignment_mode,
                    match_score,
                    mismatch_score,
                    gap_open,
                    gap_extend
                )

            st.session_state["sequence_alignment_result"] = {
                "alignment": alignment,
                "statistics": statistics,
                "sequence_type": sequence_type,
                "alignment_mode": alignment_mode
            }

            st.success("Alignment completed successfully!")

        except Exception as e:

            st.error(f"Alignment Error: {e}")

    # ======================================
    # 7. Display Results
    # ======================================

    result = st.session_state.get(
        "sequence_alignment_result"
    )

    if result is not None:

        st.divider()

        st.header("Alignment Results")

        statistics = result["statistics"]

        st.subheader("Alignment Statistics")

        col1, col2, col3 = st.columns(3)

        col1.metric(
            "Alignment Score",
            statistics["Alignment Score"]
        )

        col2.metric(
            "Identity",
            f'{statistics["Identity (%)"]}%'
        )

        col3.metric(
            "Gaps",
            statistics["Gaps"]
        )

        col1, col2, col3 = st.columns(3)

        col1.metric(
            "Matches",
            statistics["Matches"]
        )

        col2.metric(
            "Mismatches",
            statistics["Mismatches"]
        )

        col3.metric(
            "Aligned Positions",
            statistics["Aligned Positions"]
        )

        st.subheader("Alignment Visualization")

        st.code(
            str(result["alignment"]),
            language="text"
        )

        st.subheader("Detailed Statistics")

        statistics_df = pd.DataFrame(
            list(statistics.items()),
            columns=["Parameter", "Value"]
        )

        st.dataframe(
            statistics_df,
            use_container_width=True,
            hide_index=True
        )

        # ----------------------------------
        # Download Statistics
        # ----------------------------------

        csv_data = statistics_df.to_csv(
            index=False
        ).encode("utf-8")

        st.download_button(
            label="Download Alignment Statistics (CSV)",
            data=csv_data,
            file_name="sequence_alignment_statistics.csv",
            mime="text/csv"
        )

        st.success(
            "Sequence alignment analysis is ready."
        )

import os
import shutil
import subprocess
import tempfile
from collections import Counter
from io import StringIO

import streamlit as st
import pandas as pd

from Bio import SeqIO
from Bio.Seq import Seq


# ==========================================
# 1. Configuration
# ==========================================

WINDOWS_MAFFT_PATH = (
    r"E:\Hassan\Tools\mafft-7.526-win64-signed"
    r"\mafft-win\mafft.bat"
)

DNA_ALPHABET = set("ACGTRYSWKMBDHVN")

PROTEIN_ALPHABET = set("ACDEFGHIKLMNPQRSTVWY")

# IUPAC nucleotide symbols represented as sets
IUPAC_BASES = {
    "A": {"A"},
    "C": {"C"},
    "G": {"G"},
    "T": {"T"},
    "R": {"A", "G"},
    "Y": {"C", "T"},
    "S": {"G", "C"},
    "W": {"A", "T"},
    "K": {"G", "T"},
    "M": {"A", "C"},
    "B": {"C", "G", "T"},
    "D": {"A", "G", "T"},
    "H": {"A", "C", "T"},
    "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"}
}

IUPAC_CODES = {
    frozenset({"A"}): "A",
    frozenset({"C"}): "C",
    frozenset({"G"}): "G",
    frozenset({"T"}): "T",
    frozenset({"A", "G"}): "R",
    frozenset({"C", "T"}): "Y",
    frozenset({"G", "C"}): "S",
    frozenset({"A", "T"}): "W",
    frozenset({"G", "T"}): "K",
    frozenset({"A", "C"}): "M",
    frozenset({"C", "G", "T"}): "B",
    frozenset({"A", "G", "T"}): "D",
    frozenset({"A", "C", "T"}): "H",
    frozenset({"A", "C", "G"}): "V",
    frozenset({"A", "C", "G", "T"}): "N"
}


# ==========================================
# 2. FASTA Validation
# ==========================================

def read_fasta_sequences(uploaded_file):

    fasta_text = uploaded_file.getvalue().decode(
        "utf-8-sig"
    )

    if not fasta_text.strip():
        raise ValueError("FASTA file is empty.")

    if not any(
        line.strip().startswith(">")
        for line in fasta_text.splitlines()
    ):
        raise ValueError("Invalid FASTA format.")

    records = list(
        SeqIO.parse(
            StringIO(fasta_text),
            "fasta"
        )
    )

    if len(records) < 3:
        raise ValueError(
            "Please upload at least three sequences."
        )

    seen_ids = set()

    for record in records:

        if not str(record.seq).strip():
            raise ValueError(
                f"Sequence {record.id} is empty."
            )

        if record.id in seen_ids:
            raise ValueError(
                f"Duplicate FASTA identifier: {record.id}"
            )

        seen_ids.add(record.id)

    return records


# ==========================================
# 3. Sequence Type Validation
# ==========================================

def validate_records(records, sequence_type):

    alphabet = (
        DNA_ALPHABET
        if sequence_type == "DNA"
        else PROTEIN_ALPHABET
    )

    for record in records:

        sequence = str(record.seq).upper()

        invalid = set(sequence) - alphabet

        if invalid:
            raise ValueError(
                f"Invalid characters in {record.id}: "
                f"{', '.join(sorted(invalid))}"
            )

        record.seq = Seq(sequence)

    return records


# ==========================================
# 4. Run MAFFT
# ==========================================

def run_mafft(records):

    input_fasta = StringIO()

    SeqIO.write(
        records,
        input_fasta,
        "fasta"
    )

    with tempfile.TemporaryDirectory() as temp_dir:

        input_path = os.path.join(
            temp_dir,
            "input.fasta"
        )

        with open(
            input_path,
            "w",
            encoding="utf-8"
        ) as file:

            file.write(input_fasta.getvalue())

        # Windows: use the locally installed MAFFT batch file.
        if os.name == "nt":

            if not os.path.isfile(WINDOWS_MAFFT_PATH):
                raise FileNotFoundError(
                    "MAFFT was not found on Windows. "
                    f"Expected path: {WINDOWS_MAFFT_PATH}"
                )

            command = [
                "cmd.exe",
                "/c",
                WINDOWS_MAFFT_PATH,
                "--auto",
                "--inputorder",
                input_path
            ]

        # Linux: use MAFFT installed on the cloud server.
        else:

            mafft_executable = shutil.which("mafft")

            if mafft_executable is None:
                raise FileNotFoundError(
                    "MAFFT is not installed on this server. "
                    "Make sure packages.txt contains: mafft"
                )

            command = [
                mafft_executable,
                "--auto",
                "--inputorder",
                input_path
            ]

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=600
        )

        if result.returncode != 0:
            raise RuntimeError(
                result.stderr.strip()
                or "MAFFT execution failed."
            )

        aligned_records = list(
            SeqIO.parse(
                StringIO(result.stdout),
                "fasta"
            )
        )

        if not aligned_records:
            raise RuntimeError(
                "MAFFT returned an empty alignment."
            )

        if len(aligned_records) != len(records):
            raise RuntimeError(
                "Unexpected number of aligned sequences."
            )

        lengths = {
            len(record.seq)
            for record in aligned_records
        }

        if len(lengths) != 1:
            raise RuntimeError(
                "Aligned sequences have unequal lengths."
            )

        return aligned_records


# ==========================================
# 5. Consensus Helper
# ==========================================

def calculate_column_consensus(column, sequence_type):

    counts = Counter(
        character
        for character in column
        if character != "-"
    )

    if not counts:
        return "-"

    highest_count = max(counts.values())

    winners = [
        character
        for character, count in counts.items()
        if count == highest_count
    ]

    # No tie: return the most frequent symbol
    if len(winners) == 1:
        return winners[0]

    # DNA: convert tied nucleotide symbols
    # into the appropriate IUPAC ambiguity code
    if sequence_type == "DNA":

        possible_bases = set()

        for symbol in winners:

            possible_bases.update(
                IUPAC_BASES[symbol]
            )

        return IUPAC_CODES.get(
            frozenset(possible_bases),
            "N"
        )

    # Protein: X represents an ambiguous residue
    return "X"


# ==========================================
# 6. Consensus Sequence
# ==========================================

def calculate_consensus(
    aligned_records,
    sequence_type="DNA"
):

    sequences = [
        str(record.seq).upper()
        for record in aligned_records
    ]

    alignment_length = len(sequences[0])

    consensus = []

    for position in range(alignment_length):

        column = [
            sequence[position]
            for sequence in sequences
        ]

        consensus_symbol = calculate_column_consensus(
            column,
            sequence_type
        )

        consensus.append(consensus_symbol)

    return "".join(consensus)


# ==========================================
# 7. Conserved Positions
# ==========================================

def calculate_conserved_positions(aligned_records):

    sequences = [
        str(record.seq).upper()
        for record in aligned_records
    ]

    alignment_length = len(sequences[0])

    conserved = []

    for position in range(alignment_length):

        column = [
            sequence[position]
            for sequence in sequences
        ]

        if (
            len(set(column)) == 1
            and column[0] != "-"
        ):
            conserved.append(position + 1)

    return conserved


# ==========================================
# 8. Gap Analysis
# ==========================================

def calculate_gap_statistics(aligned_records):

    sequences = [
        str(record.seq)
        for record in aligned_records
    ]

    total_positions = sum(
        len(sequence)
        for sequence in sequences
    )

    total_gaps = sum(
        sequence.count("-")
        for sequence in sequences
    )

    gap_percentage = (
        total_gaps / total_positions * 100
        if total_positions else 0
    )

    return {
        "Total Sequences": len(sequences),
        "Alignment Length": len(sequences[0]),
        "Total Gaps": total_gaps,
        "Gap Percentage (%)": round(
            gap_percentage, 2
        )
    }


# ==========================================
# 9. Conservation Analysis
# ==========================================

def calculate_conservation(
    aligned_records,
    sequence_type="DNA"
):

    sequences = [
        str(record.seq).upper()
        for record in aligned_records
    ]

    alignment_length = len(sequences[0])

    data = []

    for position in range(alignment_length):

        column = [
            sequence[position]
            for sequence in sequences
        ]

        counts = Counter(
            character
            for character in column
            if character != "-"
        )

        non_gap_count = sum(counts.values())

        if non_gap_count == 0:
            conservation = 0
        else:
            conservation = (
                max(counts.values())
                / non_gap_count * 100
            )

        consensus_symbol = calculate_column_consensus(
            column,
            sequence_type
        )

        data.append({
            "Position": position + 1,
            "Consensus": consensus_symbol,
            "Conservation (%)": round(
                conservation, 2
            ),
            "Gaps": column.count("-")
        })

    return pd.DataFrame(data)


# ==========================================
# 10. Streamlit Interface
# ==========================================

def render_multiple_sequence_alignment():

    st.title("Multiple Sequence Alignment")

    st.write(
        "Align three or more DNA or Protein sequences "
        "using MAFFT."
    )

    st.divider()

    st.subheader("1. Sequence Type")

    sequence_type = st.radio(
        "Select sequence type:",
        ["DNA", "Protein"],
        horizontal=True,
        key="msa_sequence_type"
    )

    st.subheader("2. Upload FASTA File")

    uploaded_file = st.file_uploader(
        "Upload a multi-sequence FASTA file",
        type=["fasta", "fa", "fna", "fas"],
        key="msa_fasta_upload"
    )

    if uploaded_file is None:

        st.info("Upload a FASTA file to continue.")
        return

    try:

        records = read_fasta_sequences(
            uploaded_file
        )

        records = validate_records(
            records,
            sequence_type
        )

        st.success(
            f"{len(records)} sequences loaded successfully."
        )

        preview = pd.DataFrame([
            {
                "ID": record.id,
                "Description": record.description,
                "Length": len(record.seq)
            }
            for record in records
        ])

        st.dataframe(
            preview,
            use_container_width=True,
            hide_index=True
        )

        st.divider()

        st.subheader(
            "3. Run Multiple Sequence Alignment"
        )

        st.caption(
            "MAFFT automatically selects an alignment "
            "strategy using the --auto option."
        )

        if st.button(
            "Run Multiple Sequence Alignment",
            type="primary",
            use_container_width=True
        ):

            try:

                with st.spinner(
                    "MAFFT is aligning your sequences..."
                ):

                    aligned_records = run_mafft(records)

                    consensus = calculate_consensus(
                        aligned_records,
                        sequence_type
                    )

                    conserved = calculate_conserved_positions(
                        aligned_records
                    )

                    gap_stats = calculate_gap_statistics(
                        aligned_records
                    )

                    conservation_df = calculate_conservation(
                        aligned_records,
                        sequence_type
                    )

                st.session_state["msa_result"] = {
                    "records": aligned_records,
                    "consensus": consensus,
                    "conserved": conserved,
                    "gap_stats": gap_stats,
                    "conservation": conservation_df,
                    "sequence_type": sequence_type
                }

                st.success(
                    "Multiple Sequence Alignment completed!"
                )

            except Exception as error:

                st.error(f"MSA Error: {error}")

        # ==================================
        # 11. Display Results
        # ==================================

        result = st.session_state.get("msa_result")

        if result is None:
            return

        if result["sequence_type"] != sequence_type:
            return

        st.divider()

        st.header("MSA Results")

        stats = result["gap_stats"]

        col1, col2, col3 = st.columns(3)

        col1.metric(
            "Sequences",
            stats["Total Sequences"]
        )

        col2.metric(
            "Alignment Length",
            stats["Alignment Length"]
        )

        col3.metric(
            "Total Gaps",
            stats["Total Gaps"]
        )

        st.metric(
            "Gap Percentage",
            f'{stats["Gap Percentage (%)"]}%'
        )

        st.subheader(
            "Multiple Sequence Alignment"
        )

        alignment_text = "\n".join(
            f">{record.id}\n{record.seq}"
            for record in result["records"]
        )

        st.code(
            alignment_text,
            language="text"
        )

        st.subheader("Consensus Sequence")

        st.code(
            result["consensus"],
            language="text"
        )

        if sequence_type == "DNA":

            st.caption(
                "IUPAC ambiguity codes represent multiple "
                "possible nucleotides at tied positions."
            )

        st.subheader("Conserved Positions")

        conserved = result["conserved"]

        st.write(
            f"Number of fully conserved positions: "
            f"{len(conserved)}"
        )

        st.write(conserved)

        st.subheader("Conservation Analysis")

        st.dataframe(
            result["conservation"],
            use_container_width=True,
            hide_index=True
        )

        st.subheader("Export Results")

        aligned_fasta = StringIO()

        SeqIO.write(
            result["records"],
            aligned_fasta,
            "fasta"
        )

        st.download_button(
            "Download Aligned FASTA",
            data=aligned_fasta.getvalue(),
            file_name="multiple_sequence_alignment.fasta",
            mime="text/plain"
        )

        st.download_button(
            "Download Conservation CSV",
            data=result["conservation"].to_csv(
                index=False
            ),
            file_name="msa_conservation.csv",
            mime="text/csv"
        )

    except Exception as error:

        st.error(f"Input Error: {error}")

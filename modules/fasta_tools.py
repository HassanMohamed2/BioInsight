
import streamlit as st
import pandas as pd

from Bio import SeqIO
from io import StringIO, BytesIO


# ==========================================
# 1. FASTA File Reader
# ==========================================

def read_fasta_file(file_content):

    try:
        text = file_content.decode("utf-8")

        records = list(
            SeqIO.parse(StringIO(text), "fasta")
        )

        if not records:
            raise ValueError("No FASTA records found.")

        return records

    except UnicodeDecodeError:
        raise ValueError("File must use UTF-8 encoding.")

    except Exception as error:
        raise ValueError(f"FASTA reading error: {error}")


# ==========================================
# 2. Sequence Information
# ==========================================

def get_sequence_information(records):

    information = []

    for record in records:

        sequence = str(record.seq).upper()

        information.append({
            "ID": record.id,
            "Description": record.description,
            "Length": len(sequence),
            "Sequence": sequence
        })

    return information


# ==========================================
# 3. Sequence Filtering
# ==========================================

def filter_sequences(records, min_length=0, max_length=None):

    filtered = []

    for record in records:

        length = len(record.seq)

        if length < min_length:
            continue

        if max_length is not None and length > max_length:
            continue

        filtered.append(record)

    return filtered


# ==========================================
# 4. Duplicate Detection
# ==========================================

def find_duplicate_sequences(records):

    sequence_groups = {}

    for record in records:

        sequence = str(record.seq).upper()

        if sequence not in sequence_groups:
            sequence_groups[sequence] = []

        sequence_groups[sequence].append(record.id)

    duplicates = []

    for sequence, ids in sequence_groups.items():

        if len(ids) > 1:

            duplicates.append({
                "Sequence": sequence,
                "Length": len(sequence),
                "Count": len(ids),
                "Record IDs": ", ".join(ids)
            })

    return duplicates


# ==========================================
# 5. Sequence Type Detection
# ==========================================

def detect_sequence_type(sequence):

    sequence = "".join(str(sequence).upper().split())

    if not sequence:
        return "Empty"

    dna_symbols = set("ATGCN")
    rna_symbols = set("AUGCN")
    protein_symbols = set("ACDEFGHIKLMNPQRSTVWY")

    symbols = set(sequence)

    if symbols.issubset(dna_symbols):
        return "DNA"

    if symbols.issubset(rna_symbols):
        return "RNA"

    if symbols.issubset(protein_symbols):
        return "Protein"

    return "Unknown / Mixed"


# ==========================================
# 6. GC Content
# ==========================================

def calculate_gc_content(sequence):

    sequence = "".join(str(sequence).upper().split())

    valid_bases = [
        base for base in sequence
        if base in "ATGC"
    ]

    if not valid_bases:
        return None

    gc_count = valid_bases.count("G") + valid_bases.count("C")

    return (gc_count / len(valid_bases)) * 100


# ==========================================
# 7. FASTA Export
# ==========================================

def export_fasta(records):

    buffer = StringIO()

    SeqIO.write(records, buffer, "fasta")

    return buffer.getvalue()


# ==========================================
# 8. FASTA Tools Interface
# ==========================================

def render_fasta_tools():

    st.title("🧬 FASTA Tools")

    st.write(
        "A collection of tools for reading, "
        "analyzing, filtering and exporting FASTA files."
    )

    uploaded_file = st.file_uploader(
        "Upload FASTA File",
        type=["fasta", "fa", "fna", "faa", "fas", "txt"]
    )

    if uploaded_file is None:

        st.info("Upload a FASTA file to begin.")

        return

    try:

        records = read_fasta_file(
            uploaded_file.getvalue()
        )

        st.success(
            f"Successfully loaded {len(records)} sequence records."
        )

    except Exception as error:

        st.error(str(error))

        return

    # ======================================
    # General Statistics
    # ======================================

    st.divider()

    st.header("1. FASTA File Summary")

    total_records = len(records)

    lengths = [len(record.seq) for record in records]

    total_bases = sum(lengths)

    col1, col2, col3 = st.columns(3)

    col1.metric("Total Records", total_records)

    col2.metric("Total Sequence Length", total_bases)

    col3.metric(
        "Average Sequence Length",
        f"{total_bases / total_records:.2f}"
    )

    # ======================================
    # Sequence Information
    # ======================================

    st.divider()

    st.header("2. Sequence Information")

    information = get_sequence_information(records)

    information_df = pd.DataFrame([
        {
            "ID": item["ID"],
            "Description": item["Description"],
            "Length": item["Length"],
            "Type": detect_sequence_type(item["Sequence"])
        }
        for item in information
    ])

    st.dataframe(
        information_df,
        use_container_width=True,
        hide_index=True
    )

    # ======================================
    # Duplicate Detection
    # ======================================

    st.divider()

    st.header("3. Duplicate Sequence Detection")

    duplicates = find_duplicate_sequences(records)

    if duplicates:

        duplicates_df = pd.DataFrame(duplicates)

        st.warning(
            f"Found {len(duplicates)} duplicated sequence group(s)."
        )

        st.dataframe(
            duplicates_df,
            use_container_width=True,
            hide_index=True
        )

    else:

        st.success("No duplicate sequences found.")

    # ======================================
    # Sequence Filtering
    # ======================================

    st.divider()

    st.header("4. Sequence Filtering")

    min_length = st.number_input(
        "Minimum Sequence Length",
        min_value=0,
        value=0,
        step=1
    )

    max_length = st.number_input(
        "Maximum Sequence Length (0 = No Limit)",
        min_value=0,
        value=0,
        step=1
    )

    if st.button("Apply Sequence Filter"):

        if max_length != 0 and max_length < min_length:

            st.error(
                "Maximum length cannot be smaller than minimum length."
            )

        else:

            filtered_records = filter_sequences(
                records,
                min_length,
                max_length if max_length != 0 else None
            )

            st.session_state["filtered_fasta_records"] = (
                filtered_records
            )

            st.success(
                f"{len(filtered_records)} sequence(s) passed the filter."
            )

    # ======================================
    # Sequence Extraction
    # ======================================

    st.divider()

    st.header("5. Sequence Extraction")

    selected_ids = st.multiselect(
        "Select Sequence IDs:",
        options=[record.id for record in records]
    )

    if st.button("Extract Selected Sequences"):

        extracted = [
            record for record in records
            if record.id in selected_ids
        ]

        st.session_state["extracted_fasta_records"] = extracted

        st.success(
            f"Extracted {len(extracted)} sequence(s)."
        )

    # ======================================
    # GC Content Analysis
    # ======================================

    st.divider()

    st.header("6. GC Content Analysis")

    gc_data = []

    for record in records:

        sequence_type = detect_sequence_type(str(record.seq))

        if sequence_type == "DNA":

            gc_value = calculate_gc_content(str(record.seq))

            gc_data.append({
                "ID": record.id,
                "Length": len(record.seq),
                "GC Content (%)": gc_value
            })

    if gc_data:

        gc_df = pd.DataFrame(gc_data)

        st.dataframe(
            gc_df,
            use_container_width=True,
            hide_index=True
        )

    else:

        st.info(
            "No DNA sequences with unambiguous A/T/G/C bases were found."
        )

    # ======================================
    # Export
    # ======================================

    st.divider()

    st.header("7. FASTA Export")

    export_option = st.radio(
        "Choose records to export:",
        [
            "All Records",
            "Filtered Records",
            "Extracted Records"
        ]
    )

    if export_option == "All Records":

        export_records = records

    elif export_option == "Filtered Records":

        export_records = st.session_state.get(
            "filtered_fasta_records",
            []
        )

    else:

        export_records = st.session_state.get(
            "extracted_fasta_records",
            []
        )

    if export_records:

        fasta_output = export_fasta(export_records)

        st.download_button(
            "Download FASTA File",
            data=fasta_output,
            file_name="bioinsight_sequences.fasta",
            mime="text/plain"
        )

    else:

        st.info(
            "No records available for this export selection."
        )

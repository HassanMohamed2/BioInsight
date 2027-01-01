
import streamlit as st

from Bio import Entrez, SeqIO
from io import StringIO
import re


# ==========================================
# 1. NCBI Configuration
# ==========================================

Entrez.tool = "BioInsight"

DISPLAY_LIMIT = 5000


# ==========================================
# 2. Email Validation
# ==========================================

def validate_email(email):

    email = email.strip()

    pattern = r"^[^@\s]+@[^@\s]+\.[^@\s]+$"

    if not re.match(pattern, email):
        raise ValueError("Please enter a valid email address.")

    return email


# ==========================================
# 3. Fetch Metadata from NCBI
# ==========================================

def fetch_ncbi_metadata(accession, database):

    record_type = "gb" if database == "nuccore" else "gp"

    handle = None

    try:

        handle = Entrez.efetch(
            db=database,
            id=accession,
            rettype=record_type,
            retmode="text"
        )

        record = SeqIO.read(handle, "genbank")

        annotations = record.annotations

        # Do not convert record.seq to string here.
        # Some NCBI records have undefined sequence content.

        return {
            "accession": record.id,
            "name": record.name,
            "description": record.description,
            "length": len(record.seq),
            "organism": annotations.get(
                "organism", "Not specified"
            ),
            "molecule_type": annotations.get(
                "molecule_type", "Not specified"
            ),
            "taxonomy": annotations.get("taxonomy", []),
            "date": annotations.get("date", "Not specified")
        }

    finally:

        if handle is not None:
            handle.close()


# ==========================================
# 4. Fetch Actual Sequence in FASTA Format
# ==========================================

def fetch_ncbi_fasta(accession, database):

    handle = None

    try:

        handle = Entrez.efetch(
            db=database,
            id=accession,
            rettype="fasta",
            retmode="text"
        )

        fasta_text = handle.read()

        if not fasta_text or not fasta_text.strip():
            raise ValueError(
                "NCBI returned an empty FASTA response."
            )

        if not fasta_text.lstrip().startswith(">"):
            raise ValueError(
                "NCBI did not return a valid FASTA record."
            )

        fasta_record = SeqIO.read(
            StringIO(fasta_text),
            "fasta"
        )

        sequence = str(fasta_record.seq)

        if not sequence:
            raise ValueError(
                "The FASTA record contains no sequence."
            )

        return {
            "sequence": sequence,
            "fasta": fasta_text,
            "fasta_description": fasta_record.description,
            "length": len(sequence)
        }

    finally:

        if handle is not None:
            handle.close()


# ==========================================
# 5. Main Fetch Function
# ==========================================

def fetch_ncbi_sequence(accession, database, email):

    accession = accession.strip()

    if not accession:
        raise ValueError(
            "Please enter an accession number."
        )

    email = validate_email(email)

    if database not in ["nuccore", "protein"]:
        raise ValueError(
            "Unsupported NCBI database."
        )

    Entrez.email = email
    Entrez.tool = "BioInsight"

    try:

        # Retrieve actual sequence directly as FASTA
        fasta_data = fetch_ncbi_fasta(
            accession,
            database
        )

        # Retrieve metadata separately
        try:

            metadata = fetch_ncbi_metadata(
                accession,
                database
            )

        except Exception:

            # Sequence retrieval can still succeed
            # if GenBank metadata is unavailable.

            metadata = {
                "accession": accession,
                "name": "Not available",
                "description": fasta_data["fasta_description"],
                "length": fasta_data["length"],
                "organism": "Not available",
                "molecule_type": "Not available",
                "taxonomy": [],
                "date": "Not available"
            }

        # FASTA is the source of truth for sequence length
        metadata["length"] = fasta_data["length"]

        return {
            **metadata,
            "sequence": fasta_data["sequence"],
            "fasta": fasta_data["fasta"],
            "database": database
        }

    except Exception as error:

        raise RuntimeError(
            f"NCBI retrieval failed: {error}"
        ) from error


# ==========================================
# 6. NCBI Interface
# ==========================================

def render_ncbi_integration():

    st.title("🌐 NCBI Integration")

    st.write(
        "Retrieve nucleotide and protein sequences "
        "directly from NCBI."
    )

    st.info(
        "This module uses NCBI Entrez E-utilities. "
        "An active internet connection is required."
    )

    # --------------------------------------
    # Contact Email
    # --------------------------------------

    email = st.text_input(
        "Contact Email",
        placeholder="your_email@example.com",
        key="ncbi_email"
    )

    # --------------------------------------
    # Database Selection
    # --------------------------------------

    database_label = st.selectbox(
        "Select NCBI Database:",
        ["Nucleotide", "Protein"]
    )

    database_map = {
        "Nucleotide": "nuccore",
        "Protein": "protein"
    }

    database = database_map[database_label]

    # --------------------------------------
    # Accession Input
    # --------------------------------------

    accession = st.text_input(
        "Enter Accession Number:",
        placeholder="Example: NW_022170249",
        help="Use an NCBI accession number, preferably with version."
    )

    # --------------------------------------
    # Fetch Button
    # --------------------------------------

    if st.button(
        "Fetch Sequence from NCBI",
        type="primary"
    ):

        try:

            with st.spinner(
                "Retrieving sequence and metadata from NCBI..."
            ):

                result = fetch_ncbi_sequence(
                    accession,
                    database,
                    email
                )

            st.session_state["ncbi_result"] = result

            st.success(
                "Sequence retrieved successfully!"
            )

        except Exception as error:

            st.session_state.pop("ncbi_result", None)

            st.error(str(error))

    # ======================================
    # 7. Display Retrieved Record
    # ======================================

    if "ncbi_result" not in st.session_state:
        return

    result = st.session_state["ncbi_result"]

    st.divider()

    st.header("NCBI Record Information")

    col1, col2, col3 = st.columns(3)

    col1.metric(
        "Accession",
        result["accession"]
    )

    col2.metric(
        "Sequence Length",
        f"{result['length']:,} bp / aa"
    )

    col3.metric(
        "Database",
        result["database"]
    )

    st.write(
        "**Description:**",
        result["description"]
    )

    st.write(
        "**Organism:**",
        result["organism"]
    )

    st.write(
        "**Molecule Type:**",
        result["molecule_type"]
    )

    st.write(
        "**Record Date:**",
        result["date"]
    )

    # ======================================
    # 8. Taxonomy
    # ======================================

    with st.expander("Taxonomy Information"):

        taxonomy = result["taxonomy"]

        if taxonomy:
            st.write(" → ".join(taxonomy))
        else:
            st.write(
                "Taxonomy information unavailable."
            )

    # ======================================
    # 9. Sequence Preview
    # ======================================

    st.divider()

    st.subheader("Retrieved Sequence")

    sequence = result["sequence"]

    st.caption(
        f"Full sequence length: {len(sequence):,} characters"
    )

    if len(sequence) > DISPLAY_LIMIT:

        st.warning(
            f"This is a large sequence. "
            f"Showing the first {DISPLAY_LIMIT:,} characters only. "
            "Download the FASTA file to access the complete sequence."
        )

        sequence_preview = sequence[:DISPLAY_LIMIT]

    else:

        sequence_preview = sequence

    st.text_area(
        "Sequence Preview",
        value=sequence_preview,
        height=200,
        disabled=True
    )

    # ======================================
    # 10. FASTA Preview
    # ======================================

    st.subheader("FASTA Format")

    fasta_text = result["fasta"]

    if len(fasta_text) > DISPLAY_LIMIT:

        st.caption(
            "FASTA preview is limited to avoid displaying "
            "very large records."
        )

        st.code(
            fasta_text[:DISPLAY_LIMIT],
            language=None
        )

    else:

        st.code(
            fasta_text,
            language=None
        )

    # ======================================
    # 11. Download FASTA
    # ======================================

    st.divider()

    st.header("Download Sequence")

    safe_accession = re.sub(
        r"[^A-Za-z0-9_.-]",
        "_",
        result["accession"]
    )

    st.download_button(
        label="Download Complete FASTA File",
        data=result["fasta"],
        file_name=f"{safe_accession}.fasta",
        mime="text/plain"
    )

    # ======================================
    # 12. Original NCBI Record
    # ======================================

    record_database = (
        "nuccore"
        if result["database"] == "nuccore"
        else "protein"
    )

    record_url = (
        f"https://www.ncbi.nlm.nih.gov/"
        f"{record_database}/{result['accession']}"
    )

    st.link_button(
        "Open Original NCBI Record",
        record_url
    )

    # ======================================
    # 13. Scientific Note
    # ======================================

    st.caption(
        "Sequence data are retrieved in FASTA format, "
        "while metadata are retrieved separately. "
        "Always verify accession versions and record annotations "
        "before using sequences in research."
    )


import re
from io import StringIO

import streamlit as st
import pandas as pd
import plotly.express as px

from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML


# ==========================================
# 1. Configuration
# ==========================================

DNA_ALPHABET = set("ACGTRYSWKMBDHVN")
PROTEIN_ALPHABET = set("ACDEFGHIKLMNPQRSTVWYBXZJUO")

MIN_DISPLAY_QUERY_WARNING_DNA = 11
MIN_DISPLAY_QUERY_WARNING_PROTEIN = 3


# ==========================================
# 2. Query Sequence Preparation
# ==========================================

def extract_query_sequence(sequence_input):

    sequence_input = sequence_input.strip()

    if not sequence_input:
        raise ValueError("Sequence is empty.")

    description = "User supplied sequence"

    if sequence_input.startswith(">"):

        try:
            records = list(
                SeqIO.parse(
                    StringIO(sequence_input),
                    "fasta"
                )
            )

        except Exception as error:
            raise ValueError(
                f"Invalid FASTA input: {error}"
            ) from error

        if not records:
            raise ValueError(
                "No valid FASTA sequence was found."
            )

        if len(records) > 1:
            raise ValueError(
                "Please use only one FASTA sequence per BLAST search."
            )

        description = records[0].description
        sequence = str(records[0].seq)

    else:

        sequence = "".join(
            sequence_input.split()
        )

    sequence = sequence.upper()

    if not sequence:
        raise ValueError("Sequence is empty.")

    return sequence, description


# ==========================================
# 3. FASTA File Upload and Parsing
# ==========================================

def read_fasta_file(uploaded_file):

    try:
        file_content = uploaded_file.getvalue().decode("utf-8-sig")

    except UnicodeDecodeError as error:
        raise ValueError(
            "Unable to read this file. Please use a UTF-8 encoded FASTA file."
        ) from error

    if not file_content.strip():
        raise ValueError("The uploaded FASTA file is empty.")

    try:
        records = list(
            SeqIO.parse(
                StringIO(file_content),
                "fasta"
            )
        )

    except Exception as error:
        raise ValueError(
            f"FASTA parsing failed: {error}"
        ) from error

    if not records:
        raise ValueError(
            "No FASTA records were found. Check that each sequence has a header beginning with '>'."
        )

    fasta_records = []

    for record in records:

        sequence = str(record.seq).upper()

        if not sequence:
            continue

        fasta_records.append({

            "id": record.id,

            "description": record.description,

            "sequence": sequence

        })

    if not fasta_records:
        raise ValueError(
            "The FASTA file contains no non-empty sequences."
        )

    return fasta_records


# ==========================================
# 4. Sequence Validation
# ==========================================

def validate_blast_sequence(sequence, program):

    sequence, description = extract_query_sequence(sequence)

    if program == "blastn":

        allowed = DNA_ALPHABET

    elif program == "blastp":

        allowed = PROTEIN_ALPHABET

    else:

        raise ValueError(
            "Unsupported BLAST program."
        )

    invalid = sorted(
        set(sequence) - allowed
    )

    if invalid:

        raise ValueError(
            "Invalid sequence characters: "
            + ", ".join(invalid)
        )

    if not sequence.isalpha():

        raise ValueError(
            "Sequence must contain letters only."
        )

    return sequence


# ==========================================
# 5. Email Validation
# ==========================================

def validate_email(email):

    email = email.strip()

    pattern = r"^[^@\s]+@[^@\s]+\.[^@\s]+$"

    if not re.match(pattern, email):

        raise ValueError(
            "Please enter a valid contact email."
        )

    return email

# ==========================================
# 6. BLAST Search
# ==========================================

def run_blast_search(
    sequence,
    program,
    email,
    max_hits=10,
    evalue=10.0
):

    sequence = validate_blast_sequence(
        sequence,
        program
    )

    email = validate_email(email)

    if program == "blastn":

        database = "nt"

    elif program == "blastp":

        database = "nr"

    else:

        raise ValueError(
            "Unsupported BLAST program."
        )

    if not isinstance(max_hits, int) or max_hits < 1:

        raise ValueError(
            "Maximum number of hits must be a positive integer."
        )

    if not isinstance(evalue, (int, float)) or evalue <= 0:

        raise ValueError(
            "E-value must be a positive number."
        )

    NCBIWWW.email = email
    NCBIWWW.tool = "BioInsight"

    result_handle = None

    try:

        result_handle = NCBIWWW.qblast(
            program,
            database,
            sequence,
            expect=evalue,
            hitlist_size=max_hits,
            format_type="XML"
        )

        blast_record = NCBIXML.read(
            result_handle
        )

        results = []

        for hit_number, alignment in enumerate(
            blast_record.alignments,
            start=1
        ):

            hsp_count = len(alignment.hsps)

            for hsp_number, hsp in enumerate(
                alignment.hsps,
                start=1
            ):

                alignment_length = hsp.align_length

                if alignment_length > 0:

                    percent_identity = (
                        hsp.identities / alignment_length
                    ) * 100

                else:

                    percent_identity = 0.0

                query_span = abs(
                    hsp.query_end - hsp.query_start
                ) + 1

                query_coverage = min(
                    (query_span / len(sequence)) * 100,
                    100.0
                )

                results.append({

                    "Hit Number": hit_number,

                    "HSP Number": hsp_number,

                    "HSPs per Hit": hsp_count,

                    "Hit ID": alignment.hit_id,

                    "Description": alignment.hit_def,

                    "Subject Length": alignment.length,

                    "E-value": hsp.expect,

                    "Bit Score": round(hsp.bits, 2),

                    "Identity": hsp.identities,

                    "Percent Identity (%)": round(
                        percent_identity, 2
                    ),

                    "Query Coverage (%)": round(
                        query_coverage, 2
                    ),

                    "Query Span": query_span,

                    "Alignment Length": alignment_length,

                    "Query Start": hsp.query_start,

                    "Query End": hsp.query_end,

                    "Subject Start": hsp.sbjct_start,

                    "Subject End": hsp.sbjct_end,

                    "Query Alignment": hsp.query,

                    "Match": hsp.match,

                    "Subject Alignment": hsp.sbjct

                })

        return {

            "program": program,

            "database": database,

            "query_length": len(sequence),

            "query_sequence": sequence,

            "results": results,

            "max_hits": max_hits,

            "evalue_threshold": evalue

        }

    except Exception as error:

        raise RuntimeError(
            f"BLAST search failed: {error}"
        ) from error

    finally:

        if result_handle is not None:

            result_handle.close()


# ==========================================
# 7. Sort BLAST Results
# ==========================================

def sort_blast_results(results):

    if not results:

        return pd.DataFrame()

    results_df = pd.DataFrame(results)

    results_df = results_df.sort_values(
        by=[
            "E-value",
            "Bit Score",
            "Percent Identity (%)"
        ],
        ascending=[
            True,
            False,
            False
        ]
    ).reset_index(drop=True)

    return results_df


# ==========================================
# 8. Best HSP per Hit
# ==========================================

def get_best_hit_per_sequence(results_df):

    if results_df.empty:

        return results_df

    best_hits = results_df.drop_duplicates(
        subset=["Hit ID"],
        keep="first"
    ).copy()

    return best_hits.reset_index(drop=True)


# ==========================================
# 9. Scientific Interpretation
# ==========================================

def interpret_blast_result(result):

    identity = result["Percent Identity (%)"]

    coverage = result["Query Coverage (%)"]

    evalue = result["E-value"]

    alignment_length = result["Alignment Length"]

    warnings = []

    if alignment_length < 30:

        warnings.append(
            "Short alignment: interpretation requires "
            "additional biological context."
        )

    if coverage < 50:

        warnings.append(
            "Low query coverage: less than 50% "
            "of the query is covered by this HSP."
        )

    if identity < 50:

        warnings.append(
            "Low percentage identity. Examine the "
            "alignment and biological context carefully."
        )

    if evalue <= 1e-50:

        interpretation = (
            "Very low E-value: strong statistical evidence "
            "against a random match under this search model."
        )

    elif evalue <= 1e-10:

        interpretation = (
            "Low E-value: strong statistical evidence "
            "of sequence similarity."
        )

    elif evalue <= 1e-5:

        interpretation = (
            "Potentially significant sequence similarity. "
            "Review identity, coverage and alignment length."
        )

    elif evalue <= 0.01:

        interpretation = (
            "Limited statistical evidence. "
            "Additional investigation is recommended."
        )

    else:

        interpretation = (
            "Weak statistical evidence against a random match."
        )

    return {

        "interpretation": interpretation,

        "warnings": warnings

    }


# ==========================================
# 10. Scientific Explanation
# ==========================================

def get_metric_explanation():

    return {

        "E-value": (
            "Expected number of alignments with an equal or "
            "better score that could occur by chance in the "
            "searched database under the BLAST statistical model."
        ),

        "Bit Score": (
            "Normalized alignment score. Higher scores indicate "
            "better alignments under the scoring system."
        ),

        "Percent Identity": (
            "Percentage of identical aligned positions. "
            "The denominator is the alignment length, including gaps."
        ),

        "Query Coverage": (
            "Percentage of the query sequence covered by this HSP. "
            "Coverage may differ between separate HSPs of the same hit."
        ),

        "HSP": (
            "High-scoring Segment Pair: a locally aligned region "
            "between the query and a database sequence."
        )

    }

# ==========================================
# 11. BLAST Interface
# ==========================================

def render_blast_analysis():

    st.title("🔬 BLAST Analysis")

    st.write(
        "Compare DNA or protein sequences against "
        "NCBI reference databases."
    )

    st.info(
        "This module uses NCBI remote BLAST. "
        "An internet connection is required."
    )

    # ======================================
    # Contact Email
    # ======================================

    email = st.text_input(
        "Contact Email",
        placeholder="your_email@example.com",
        key="blast_email"
    )

    # ======================================
    # BLAST Program
    # ======================================

    program_label = st.selectbox(
        "Select BLAST Program:",
        [
            "BLASTN - DNA vs DNA",
            "BLASTP - Protein vs Protein"
        ],
        key="blast_program"
    )

    program_map = {

        "BLASTN - DNA vs DNA": "blastn",

        "BLASTP - Protein vs Protein": "blastp"

    }

    program = program_map[program_label]

    # ======================================
    # Input Method
    # ======================================

    input_method = st.radio(
        "Choose Sequence Input Method:",
        [
            "Upload FASTA File",
            "Enter Sequence Manually"
        ],
        horizontal=True,
        key="blast_input_method"
    )

    sequence_input = ""

    # ======================================
    # FASTA File Upload
    # ======================================

    if input_method == "Upload FASTA File":

        uploaded_file = st.file_uploader(
            "Upload your FASTA file:",
            type=["fasta", "fa", "fna", "fas"],
            help="Supported extensions: .fasta, .fa, .fna, .fas",
            key="blast_fasta_uploader"
        )

        if uploaded_file is not None:

            try:

                fasta_records = read_fasta_file(
                    uploaded_file
                )

                st.success(
                    f"Successfully loaded {len(fasta_records)} FASTA record(s)."
                )

                selected_record_index = st.selectbox(
                    "Select one sequence for BLAST:",
                    range(len(fasta_records)),
                    format_func=lambda i: (
                        f"{fasta_records[i]['id']} "
                        f"({len(fasta_records[i]['sequence']):,} letters)"
                    ),
                    key="blast_selected_fasta_record"
                )

                selected_record = fasta_records[
                    selected_record_index
                ]

                sequence_input = (
                    f">{selected_record['description']}\n"
                    f"{selected_record['sequence']}"
                )

                st.markdown(
                    "**Selected FASTA Record Preview:**"
                )

                st.code(
                    sequence_input[:2000],
                    language=None
                )

                if len(sequence_input) > 2000:

                    st.caption(
                        "Preview truncated. The complete sequence "
                        "will be used for BLAST."
                    )

            except Exception as error:

                st.error(str(error))

    # ======================================
    # Manual Sequence Input
    # ======================================

    else:

        sequence_input = st.text_area(
            "Enter Query Sequence:",
            height=180,
            placeholder=(
                "Paste Raw Sequence or one FASTA record here...\n"
                ">MySequence\n"
                "ATGCGTACGTAGCTAG"
            ),
            key="blast_sequence_input"
        )

    # ======================================
    # Query Preview and Validation
    # ======================================

    if sequence_input.strip():

        try:

            preview_sequence = validate_blast_sequence(
                sequence_input,
                program
            )

            st.caption(
                f"Query length: {len(preview_sequence):,} "
                f"{'nucleotides' if program == 'blastn' else 'amino acids'}"
            )

            if (
                program == "blastn"
                and len(preview_sequence)
                < MIN_DISPLAY_QUERY_WARNING_DNA
            ):

                st.warning(
                    "This is a very short DNA query. "
                    "The default BLASTN word size is 11, so "
                    "a short query may return no significant hits."
                )

            elif (
                program == "blastp"
                and len(preview_sequence)
                < MIN_DISPLAY_QUERY_WARNING_PROTEIN
            ):

                st.warning(
                    "This is a very short protein query. "
                    "It may not produce meaningful BLASTP results."
                )

        except ValueError as error:

            st.error(str(error))

    # ======================================
    # Search Settings
    # ======================================

    col1, col2 = st.columns(2)

    with col1:

        max_hits = st.selectbox(
            "Maximum Number of Hits:",
            [5, 10, 25, 50],
            index=1,
            key="blast_max_hits"
        )

    with col2:

        evalue = st.selectbox(
            "E-value Threshold:",
            [
                0.001,
                0.01,
                1.0,
                10.0
            ],
            index=3,
            key="blast_evalue"
        )

    # ======================================
    # Run BLAST
    # ======================================

    if st.button(
        "Run BLAST Search",
        type="primary"
    ):

        try:

            if not sequence_input.strip():

                raise ValueError(
                    "Please upload a FASTA file or enter a sequence first."
                )

            clean_sequence = validate_blast_sequence(
                sequence_input,
                program
            )

            with st.spinner(
                "Submitting BLAST search to NCBI. "
                "This may take some time..."
            ):

                result = run_blast_search(
                    clean_sequence,
                    program,
                    email,
                    max_hits,
                    evalue
                )

            st.session_state["blast_result"] = result

            st.success(
                "BLAST search completed successfully!"
            )

        except Exception as error:

            st.session_state.pop(
                "blast_result",
                None
            )

            st.error(str(error))

    # ======================================
    # Display Results
    # ======================================

    if "blast_result" not in st.session_state:

        return

    result = st.session_state["blast_result"]

    st.divider()

    st.header("BLAST Search Summary")

    # ======================================
    # Search Summary
    # ======================================

    col1, col2, col3 = st.columns(3)

    col1.metric(
        "Program",
        result["program"].upper()
    )

    col2.metric(
        "Database",
        result["database"]
    )

    col3.metric(
        "Query Length",
        f"{result['query_length']:,}"
    )

    st.write(
        "**E-value Threshold:**",
        result["evalue_threshold"]
    )

    st.write(
        "**Maximum Hits Requested:**",
        result["max_hits"]
    )

    # ======================================
    # Results Table Preparation
    # ======================================

    results = result["results"]

    st.subheader("Sequence Similarity Results")

    if not results:

        st.warning(
            "No alignments were returned for this query "
            "under the selected search settings."
        )

        st.info(
            "Check the query sequence, search parameters, "
            "or database choice. Short sequences may require "
            "a different BLAST strategy."
        )

        return

    results_df = sort_blast_results(results)

    best_hits_df = get_best_hit_per_sequence(
        results_df
    )

    # ======================================
    # Hit and HSP Counts
    # ======================================

    col1, col2, col3 = st.columns(3)

    col1.metric(
        "Distinct Database Hits",
        len(best_hits_df)
    )

    col2.metric(
        "Total HSPs",
        len(results_df)
    )

    col3.metric(
        "Database",
        result["database"]
    )

    st.caption(
        "A single database Hit can contain multiple HSPs. "
        "Each HSP represents a separate aligned region."
    )

    # ======================================
    # Best Hit Summary
    # ======================================

    st.divider()

    st.subheader("Best Matching Sequence")

    best_hit = best_hits_df.iloc[0]

    col1, col2, col3, col4 = st.columns(4)

    col1.metric(
        "Percent Identity",
        f"{best_hit['Percent Identity (%)']}%"
    )

    col2.metric(
        "Query Coverage",
        f"{best_hit['Query Coverage (%)']}%"
    )

    col3.metric(
        "E-value",
        f"{best_hit['E-value']:.2e}"
    )

    col4.metric(
        "Bit Score",
        best_hit["Bit Score"]
    )

    st.write(
        "**Best Hit Description:**",
        best_hit["Description"]
    )

    st.write(
        "**NCBI Hit ID:**",
        best_hit["Hit ID"]
    )

    # ======================================
    # All HSP Results
    # ======================================

    st.divider()

    st.subheader("All Alignment Results (HSPs)")

    display_columns = [

        "Hit Number",

        "HSP Number",

        "HSPs per Hit",

        "Hit ID",

        "Description",

        "Subject Length",

        "E-value",

        "Bit Score",

        "Identity",

        "Percent Identity (%)",

        "Query Coverage (%)",

        "Alignment Length"

    ]

    st.dataframe(
        results_df[display_columns],
        use_container_width=True,
        hide_index=True
    )

    # ======================================
    # Best HSP per Distinct Hit
    # ======================================

    st.divider()

    st.subheader("Best HSP for Each Database Hit")

    best_hit_columns = [

        "Hit Number",

        "Hit ID",

        "Description",

        "E-value",

        "Bit Score",

        "Percent Identity (%)",

        "Query Coverage (%)",

        "Alignment Length"

    ]

    st.dataframe(
        best_hits_df[best_hit_columns],
        use_container_width=True,
        hide_index=True
    )

    # ======================================
    # Top Hits Comparison Chart
    # ======================================

    st.divider()

    st.subheader("Top Hits Comparison")

    top_hits = best_hits_df.head(10).copy()

    chart_data = top_hits[

        [
            "Hit ID",

            "Percent Identity (%)",

            "Query Coverage (%)"

        ]

    ].melt(

        id_vars=["Hit ID"],

        var_name="Metric",

        value_name="Percentage"

    )

    fig = px.bar(
        chart_data,
        x="Hit ID",
        y="Percentage",
        color="Metric",
        barmode="group",
        range_y=[0, 100],
        title="Identity and Query Coverage of Best HSP per Hit",
        labels={
            "Hit ID": "NCBI Hit",
            "Percentage": "Percentage (%)",
            "Metric": "Alignment Metric"
        }
    )

    fig.update_layout(
        xaxis_tickangle=-45,
        height=500
    )

    st.plotly_chart(
        fig,
        use_container_width=True
    )

    # ======================================
    # Alignment Details
    # ======================================

    st.divider()

    st.subheader("Alignment Details")

    selected_hit = st.selectbox(
        "Select Alignment:",
        range(len(results_df)),
        format_func=lambda i: (
            f"Hit {results_df.iloc[i]['Hit Number']} | "
            f"HSP {results_df.iloc[i]['HSP Number']} | "
            f"{results_df.iloc[i]['Hit ID']} | "
            f"E-value: {results_df.iloc[i]['E-value']:.2e}"
        ),
        key="blast_selected_alignment"
    )

    selected_result = results_df.iloc[
        selected_hit
    ].to_dict()

    col1, col2, col3 = st.columns(3)

    col1.metric(
        "Percent Identity",
        f"{selected_result['Percent Identity (%)']}%"
    )

    col2.metric(
        "Query Coverage",
        f"{selected_result['Query Coverage (%)']}%"
    )

    col3.metric(
        "Bit Score",
        selected_result["Bit Score"]
    )

    st.write(
        "**E-value:**",
        selected_result["E-value"]
    )

    st.write(
        "**Alignment Length:**",
        selected_result["Alignment Length"]
    )

    st.write(
        "**Query Coordinates:**",
        f"{selected_result['Query Start']} - "
        f"{selected_result['Query End']}"
    )

    st.write(
        "**Subject Coordinates:**",
        f"{selected_result['Subject Start']} - "
        f"{selected_result['Subject End']}"
    )

    st.write(
        "**HSP Number:**",
        f"{selected_result['HSP Number']} "
        f"of {selected_result['HSPs per Hit']}"
    )

    # ======================================
    # Scientific Interpretation
    # ======================================

    st.divider()

    st.subheader("Scientific Interpretation")

    assessment = interpret_blast_result(
        selected_result
    )

    st.info(
        assessment["interpretation"]
    )

    if assessment["warnings"]:

        st.warning(
            "Alignment Quality Warnings"
        )

        for warning in assessment["warnings"]:

            st.warning(warning)

    else:

        st.success(
            "No basic alignment-quality warnings detected."
        )

    # ======================================
    # Metric Explanations
    # ======================================

    with st.expander(
        "Scientific Explanation of BLAST Metrics"
    ):

        explanations = get_metric_explanation()

        for metric, explanation in explanations.items():

            st.markdown(
                f"**{metric}:** {explanation}"
            )

    st.caption(
        "Interpretation thresholds are heuristic, not universal "
        "biological standards. Statistical significance and sequence "
        "similarity do not independently establish protein function, "
        "orthology, or evolutionary homology."
    )

    # ======================================
    # Alignment Visualization
    # ======================================

    st.divider()

    st.subheader("Sequence Alignment")

    st.write("**Query Alignment:**")

    st.code(
        selected_result["Query Alignment"],
        language=None
    )

    st.write("**Match:**")

    st.code(
        selected_result["Match"],
        language=None
    )

    st.write("**Subject Alignment:**")

    st.code(
        selected_result["Subject Alignment"],
        language=None
    )

    # ======================================
    # Export Results
    # ======================================

    st.divider()

    st.header("Export BLAST Results")

    csv_data = results_df.to_csv(
        index=False
    ).encode("utf-8-sig")

    st.download_button(
        label="Download All HSP Results (CSV)",
        data=csv_data,
        file_name="bioinsight_blast_all_hsps.csv",
        mime="text/csv"
    )

    best_hits_csv = best_hits_df.to_csv(
        index=False
    ).encode("utf-8-sig")

    st.download_button(
        label="Download Best Hit per Sequence (CSV)",
        data=best_hits_csv,
        file_name="bioinsight_blast_best_hits.csv",
        mime="text/csv"
    )

    # ======================================
    # Scientific Notes
    # ======================================

    st.divider()

    st.subheader("Research Notes")

    st.markdown(
        """
        - BLAST identifies regions of local sequence similarity.
        - E-value depends on database size and search parameters.
        - Percent Identity measures identical aligned positions.
        - Query Coverage measures the fraction of the query covered
          by the selected HSP.
        - Different HSPs can represent different regions of the same hit.
        - Sequence similarity alone does not prove identical biological
          function or evolutionary relationship.
        - Always inspect the original NCBI record and alignment
          before drawing biological conclusions.
        """
    )

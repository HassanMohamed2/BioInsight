
import streamlit as st
import plotly.express as px
import pandas as pd
import math

from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio import SeqIO
from io import StringIO, BytesIO

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_CENTER
from reportlab.platypus import (
    SimpleDocTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
    PageBreak
)


# ==========================================
# 1. Protein Sequence Validation
# ==========================================

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")


def validate_protein(sequence):
    sequence = "".join(str(sequence).upper().split())

    if not sequence:
        raise ValueError("Protein sequence is empty.")

    invalid = sorted(set(sequence) - VALID_AA)

    if invalid:
        raise ValueError(
            "Invalid amino acid symbols: " + ", ".join(invalid)
        )

    return sequence


# ==========================================
# 2. Protein Statistics
# ==========================================

def calculate_protein_statistics(sequence):

    sequence = validate_protein(sequence)

    analysis = ProteinAnalysis(sequence)

    length = len(sequence)

    counts = {
        aa: sequence.count(aa)
        for aa in sorted(VALID_AA)
    }

    percentages = {
        aa: (count / length) * 100
        for aa, count in counts.items()
    }

    molecular_weight = analysis.molecular_weight()
    isoelectric_point = analysis.isoelectric_point()
    aromaticity = analysis.aromaticity()
    instability_index = analysis.instability_index()
    gravy = analysis.gravy()

    return {
        "Length": length,
        "Molecular Weight (Da)": molecular_weight,
        "Isoelectric Point (pI)": isoelectric_point,
        "Aromaticity": aromaticity,
        "Instability Index": instability_index,
        "GRAVY": gravy,
        "Counts": counts,
        "Percentages": percentages
    }


# ==========================================
# 3. Protein Secondary Structure Prediction
# ==========================================

def calculate_secondary_structure(sequence):

    sequence = validate_protein(sequence)

    analysis = ProteinAnalysis(sequence)

    helix, turn, sheet = analysis.secondary_structure_fraction()

    return {
        "Helix": helix * 100,
        "Turn": turn * 100,
        "Sheet": sheet * 100
    }


# ==========================================
# 4. Protein PDF Report
# ==========================================

def generate_protein_pdf(sequence, statistics, secondary):

    buffer = BytesIO()

    document = SimpleDocTemplate(
        buffer,
        pagesize=A4,
        rightMargin=40,
        leftMargin=40,
        topMargin=40,
        bottomMargin=40
    )

    styles = getSampleStyleSheet()

    title_style = ParagraphStyle(
        "ProteinTitle",
        parent=styles["Title"],
        alignment=TA_CENTER,
        textColor=colors.darkblue,
        fontSize=20,
        spaceAfter=20
    )

    story = []

    story.append(
        Paragraph("BioInsight - Protein Analysis Report", title_style)
    )

    story.append(Spacer(1, 15))

    story.append(Paragraph("Protein Statistics", styles["Heading2"]))

    stats_data = [["Parameter", "Value"]]

    for key in [
        "Length",
        "Molecular Weight (Da)",
        "Isoelectric Point (pI)",
        "Aromaticity",
        "Instability Index",
        "GRAVY"
    ]:

        value = statistics[key]

        if isinstance(value, float):
            value = f"{value:.4f}"

        stats_data.append([key, str(value)])

    stats_table = Table(stats_data, colWidths=[230, 220])

    stats_table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.darkblue),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
        ("PADDING", (0, 0), (-1, -1), 7),
    ]))

    story.append(stats_table)

    story.append(Spacer(1, 20))

    story.append(
        Paragraph("Amino Acid Composition", styles["Heading2"])
    )

    composition_data = [["Amino Acid", "Count", "Percentage"]]

    for aa in sorted(VALID_AA):

        count = statistics["Counts"][aa]
        percentage = statistics["Percentages"][aa]

        composition_data.append([
            aa,
            str(count),
            f"{percentage:.2f}%"
        ])

    composition_table = Table(
        composition_data,
        colWidths=[120, 120, 120]
    )

    composition_table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.darkblue),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
        ("PADDING", (0, 0), (-1, -1), 5),
    ]))

    story.append(composition_table)

    story.append(Spacer(1, 20))

    story.append(
        Paragraph("Secondary Structure Estimation", styles["Heading2"])
    )

    secondary_data = [
        ["Structure", "Percentage"],
        ["Alpha Helix", f"{secondary['Helix']:.2f}%"],
        ["Turn", f"{secondary['Turn']:.2f}%"],
        ["Beta Sheet", f"{secondary['Sheet']:.2f}%"]
    ]

    secondary_table = Table(secondary_data, colWidths=[230, 150])

    secondary_table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.darkblue),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
        ("PADDING", (0, 0), (-1, -1), 7),
    ]))

    story.append(secondary_table)

    story.append(Spacer(1, 20))

    story.append(
        Paragraph("Protein Sequence", styles["Heading2"])
    )

    formatted_sequence = "<br/>".join(
        sequence[i:i + 60]
        for i in range(0, len(sequence), 60)
    )

    story.append(
        Paragraph(formatted_sequence, styles["Code"])
    )

    story.append(Spacer(1, 15))

    story.append(
        Paragraph(
            "Scientific note: Molecular descriptors and secondary "
            "structure fractions are computational estimates. "
            "They do not replace experimental protein characterization "
            "or validated structural prediction methods.",
            styles["Italic"]
        )
    )

    def add_page_number(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 9)
        canvas.drawRightString(
            A4[0] - 40,
            20,
            f"Page {doc.page}"
        )
        canvas.restoreState()

    document.build(
        story,
        onFirstPage=add_page_number,
        onLaterPages=add_page_number
    )

    buffer.seek(0)

    return buffer


# ==========================================
# 5. Main Protein Analysis Interface
# ==========================================

def render_protein_analysis():

    st.title("🧬 Protein Analysis")

    st.write(
        "Analyze protein sequences using computational "
        "biochemical descriptors."
    )

    input_method = st.radio(
        "Choose input method:",
        ["Manual Sequence", "Upload FASTA File"],
        horizontal=True
    )

    sequence = ""

    if input_method == "Manual Sequence":

        sequence = st.text_area(
            "Enter Protein Sequence:",
            height=150,
            placeholder="Example: MKWVTFISLLLLFSSAYS"
        )

    else:

        uploaded_file = st.file_uploader(
            "Upload Protein FASTA File",
            type=["fasta", "fa", "faa", "txt"]
        )

        if uploaded_file is not None:

            try:

                records = list(
                    SeqIO.parse(
                        StringIO(
                            uploaded_file.getvalue().decode("utf-8")
                        ),
                        "fasta"
                    )
                )

                if not records:
                    st.error("No FASTA records found.")

                else:

                    selected_record = st.selectbox(
                        "Select Protein Record:",
                        range(len(records)),
                        format_func=lambda i: (
                            f"{records[i].id} - "
                            f"{records[i].description}"
                        )
                    )

                    sequence = str(records[selected_record].seq)

            except Exception as error:

                st.error(f"FASTA reading error: {error}")

    if st.button("Analyze Protein", type="primary"):

        try:

            sequence = validate_protein(sequence)

            statistics = calculate_protein_statistics(sequence)

            secondary = calculate_secondary_structure(sequence)

            st.session_state["protein_sequence"] = sequence
            st.session_state["protein_statistics"] = statistics
            st.session_state["protein_secondary"] = secondary

            st.success("Protein analysis completed successfully.")

        except Exception as error:

            st.session_state.pop("protein_sequence", None)
            st.session_state.pop("protein_statistics", None)
            st.session_state.pop("protein_secondary", None)

            st.error(f"Analysis error: {error}")

    if "protein_statistics" not in st.session_state:
        return

    sequence = st.session_state["protein_sequence"]
    statistics = st.session_state["protein_statistics"]
    secondary = st.session_state["protein_secondary"]

    st.divider()

    st.header("1. Protein Statistics")

    col1, col2, col3 = st.columns(3)

    col1.metric("Length", f"{statistics['Length']} aa")

    col2.metric(
        "Molecular Weight",
        f"{statistics['Molecular Weight (Da)']:.2f} Da"
    )

    col3.metric(
        "Isoelectric Point",
        f"{statistics['Isoelectric Point (pI)']:.2f}"
    )

    col4, col5, col6 = st.columns(3)

    col4.metric(
        "Aromaticity",
        f"{statistics['Aromaticity']:.4f}"
    )

    col5.metric(
        "Instability Index",
        f"{statistics['Instability Index']:.2f}"
    )

    col6.metric(
        "GRAVY",
        f"{statistics['GRAVY']:.4f}"
    )

    st.divider()

    st.header("2. Amino Acid Composition")

    composition_df = pd.DataFrame({
        "Amino Acid": list(statistics["Counts"].keys()),
        "Count": list(statistics["Counts"].values()),
        "Percentage": list(statistics["Percentages"].values())
    })

    fig = px.bar(
        composition_df,
        x="Amino Acid",
        y="Count",
        title="Amino Acid Distribution",
        text="Count"
    )

    st.plotly_chart(fig, use_container_width=True)

    st.dataframe(
        composition_df,
        use_container_width=True,
        hide_index=True
    )

    st.divider()

    st.header("3. Secondary Structure Estimation")

    secondary_df = pd.DataFrame({
        "Structure": ["Alpha Helix", "Turn", "Beta Sheet"],
        "Percentage": [
            secondary["Helix"],
            secondary["Turn"],
            secondary["Sheet"]
        ]
    })

    fig2 = px.pie(
        secondary_df,
        names="Structure",
        values="Percentage",
        title="Predicted Secondary Structure Fractions"
    )

    st.plotly_chart(fig2, use_container_width=True)

    st.dataframe(
        secondary_df,
        use_container_width=True,
        hide_index=True
    )

    st.caption(
        "These are Chou–Fasman propensity-based estimates, "
        "not experimentally determined structures."
    )

    st.divider()

    st.header("4. Protein Sequence")

    st.code(sequence, language=None)

    st.divider()




    st.divider()

    st.header("5. Protein Motif Detection")

    st.write(
        "Search for specific amino acid patterns "
        "using Regular Expressions (Regex)."
    )

    motif_options = {
        "Custom Pattern": "",
        "N-glycosylation sequon": "N[^P][ST]",
        "P-loop-like pattern": "[AG]....GK[ST]",
        "Poly-Glycine": "G{3,}",
        "Poly-Lysine": "K{3,}",
        "Poly-Proline": "P{3,}"
    }

    selected_motif = st.selectbox(
        "Select Motif Pattern:",
        list(motif_options.keys())
    )

    default_pattern = motif_options[selected_motif]

    custom_pattern = st.text_input(
        "Enter Regex Pattern:",
        value=default_pattern,
        help="Use amino acid symbols and Regex syntax."
    )

    if st.button("Search Protein Motifs"):

        try:

            if not custom_pattern.strip():
                st.warning("Please enter a motif pattern.")

            else:

                motif_results = find_protein_motifs(
                    sequence,
                    custom_pattern
                )

                if motif_results:

                    st.success(
                        f"Found {len(motif_results)} motif occurrence(s)."
                    )

                    motif_df = pd.DataFrame(motif_results)

                    st.dataframe(
                        motif_df,
                        use_container_width=True,
                        hide_index=True
                    )

                    motif_csv = motif_df.to_csv(
                        index=False
                    ).encode("utf-8-sig")

                    st.download_button(
                        "Download Motif Results CSV",
                        data=motif_csv,
                        file_name="protein_motifs.csv",
                        mime="text/csv"
                    )

                else:

                    st.info("No matching motifs were found.")

        except Exception as error:

            st.error(f"Motif search error: {error}")






    st.divider()

    st.header("6. Protein Functional Properties")

    # 1. Aliphatic Index

    aliphatic_index = calculate_aliphatic_index(sequence)

    st.subheader("Aliphatic Index")

    st.metric(
        "Aliphatic Index",
        f"{aliphatic_index:.2f}"
    )

    st.caption(
        "Calculated using the classical A, V, I and L composition formula."
    )

    # 2. Protein Charge

    st.subheader("Net Charge Estimation")

    selected_ph = st.slider(
        "Select pH:",
        min_value=0.0,
        max_value=14.0,
        value=7.0,
        step=0.1,
        key="protein_selected_ph"
    )

    protein_charge = calculate_protein_charge(
        sequence,
        selected_ph
    )

    st.metric(
        f"Estimated Net Charge at pH {selected_ph:.1f}",
        f"{protein_charge:.3f}"
    )

    # 3. Hydrophobicity Profile

    st.subheader("Hydrophobicity Profile")

    max_window = min(30, len(sequence))

    window_size = st.slider(
        "Window Size:",
        min_value=1,
        max_value=max_window,
        value=min(9, max_window),
        key="protein_hydro_window"
    )

    hydrophobicity = calculate_hydrophobicity_profile(
        sequence,
        window_size
    )

    hydro_df = pd.DataFrame({
        "Position": list(
            range(
                (window_size + 1) // 2,
                (window_size + 1) // 2 + len(hydrophobicity)
            )
        ),
        "Hydrophobicity": hydrophobicity
    })

    hydro_fig = px.line(
        hydro_df,
        x="Position",
        y="Hydrophobicity",
        title="Kyte-Doolittle Hydrophobicity Profile"
    )

    hydro_fig.add_hline(
        y=0,
        line_dash="dash"
    )

    st.plotly_chart(
        hydro_fig,
        use_container_width=True
    )

    # 4. Cysteine Positions

    st.subheader("Cysteine Residues")

    cysteine_positions = calculate_cysteine_positions(sequence)

    st.metric(
        "Number of Cysteine Residues",
        len(cysteine_positions)
    )

    if cysteine_positions:

        st.write(
            "Cysteine positions:",
            ", ".join(map(str, cysteine_positions))
        )

    else:

        st.info("No cysteine residues found.")




    st.header("5. Export Results")

    csv_buffer = composition_df.to_csv(
        index=False
    ).encode("utf-8-sig")

    st.download_button(
        "Download Amino Acid Composition CSV",
        data=csv_buffer,
        file_name="protein_composition.csv",
        mime="text/csv"
    )

    fasta_data = f">BioInsight_Protein_Sequence\n{sequence}\n"

    st.download_button(
        "Download Protein FASTA",
        data=fasta_data,
        file_name="protein_sequence.fasta",
        mime="text/plain"
    )

    try:

        pdf_buffer = generate_protein_pdf(
            sequence,
            statistics,
            secondary
        )

        st.download_button(
            "Download Protein Analysis PDF",
            data=pdf_buffer,
            file_name="protein_analysis_report.pdf",
            mime="application/pdf"
        )

    except Exception as error:

        st.error(f"PDF generation error: {error}")


# ==========================================
# 6. Protein Motif Detection
# ==========================================

import re


def find_protein_motifs(sequence, pattern):

    sequence = validate_protein(sequence)

    try:
        regex = re.compile(pattern)
    except re.error as error:
        raise ValueError(f"Invalid motif pattern: {error}")

    matches = []

    for match in regex.finditer(sequence):

        matches.append({
            "Motif": match.group(),
            "Start": match.start() + 1,
            "End": match.end(),
            "Length": len(match.group())
        })

    return matches





# ==========================================
# 7. Protein Functional Properties
# ==========================================

from Bio.SeqUtils.ProtParam import ProteinAnalysis


def calculate_aliphatic_index(sequence):

    sequence = validate_protein(sequence)

    analysis = ProteinAnalysis(sequence)

    return analysis.gravy() if False else (
        100 * (
            sequence.count("A") / len(sequence)
            + 2.9 * sequence.count("V") / len(sequence)
            + 3.9 * (
                sequence.count("I") + sequence.count("L")
            ) / len(sequence)
        )
    )


def calculate_cysteine_positions(sequence):

    sequence = validate_protein(sequence)

    return [
        index + 1
        for index, amino_acid in enumerate(sequence)
        if amino_acid == "C"
    ]


def calculate_hydrophobicity_profile(sequence, window_size=9):

    sequence = validate_protein(sequence)

    if window_size < 1 or window_size > len(sequence):
        raise ValueError(
            "Window size must be between 1 and sequence length."
        )

    analysis = ProteinAnalysis(sequence)

    scale = analysis.protein_scale(
        param_dict={
            "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5,
            "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4,
            "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
            "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8,
            "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2
        },
        window=window_size,
        edge=0.0
    )

    return scale


def calculate_protein_charge(sequence, ph=7.0):

    sequence = validate_protein(sequence)

    analysis = ProteinAnalysis(sequence)

    return analysis.charge_at_pH(ph)

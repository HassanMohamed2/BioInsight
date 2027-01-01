
import math
from io import BytesIO, StringIO
from xml.sax.saxutils import escape

import pandas as pd
import plotly.express as px
import streamlit as st

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import cm
from reportlab.platypus import (
    SimpleDocTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)
from reportlab.graphics.shapes import Drawing, Rect, String


# =========================================================
# 1. DNA QUALITY CONTROL
# =========================================================

def calculate_dna_quality(sequence):
    """Calculate descriptive DNA sequence quality indicators."""

    sequence = str(sequence).upper()
    length = len(sequence)

    if length == 0:
        return None

    counts = {base: sequence.count(base) for base in "ATGCN"}

    n_percentage = (counts["N"] / length) * 100

    canonical_count = (
        counts["A"] + counts["T"] +
        counts["G"] + counts["C"]
    )

    if canonical_count:
        gc_percentage = (
            (counts["G"] + counts["C"]) / canonical_count
        ) * 100
    else:
        gc_percentage = 0.0

    # Shannon entropy
    entropy = 0.0

    if canonical_count:
        for base in "ATGC":
            count = counts[base]

            if count:
                probability = count / canonical_count
                entropy -= probability * math.log2(probability)

    # Longest homopolymer
    longest_homopolymer = 0
    current_run = 0
    previous_base = None

    for base in sequence:

        if base == "N":
            current_run = 0
            previous_base = None
            continue

        if base == previous_base:
            current_run += 1
        else:
            current_run = 1
            previous_base = base

        longest_homopolymer = max(
            longest_homopolymer,
            current_run
        )

    # Low complexity windows
    window_size = 20
    low_complexity_windows = []

    if length >= window_size:

        for start in range(length - window_size + 1):

            window = sequence[start:start + window_size]

            if "N" in window:
                continue

            window_entropy = 0.0

            for base in "ATGC":

                count = window.count(base)

                if count:
                    probability = count / window_size
                    window_entropy -= (
                        probability * math.log2(probability)
                    )

            if window_entropy < 1.2:

                low_complexity_windows.append({
                    "start": start + 1,
                    "end": start + window_size,
                    "sequence": window,
                    "entropy": round(window_entropy, 3)
                })

    # Tandem repeats
    tandem_repeats = []

    for motif_length in range(1, 7):

        i = 0

        while i <= length - motif_length * 3:

            motif = sequence[i:i + motif_length]

            if "N" in motif:
                i += 1
                continue

            repeat_count = 1
            j = i + motif_length

            while (
                j + motif_length <= length
                and sequence[j:j + motif_length] == motif
            ):
                repeat_count += 1
                j += motif_length

            if repeat_count >= 3:

                tandem_repeats.append({
                    "motif": motif,
                    "repeat_count": repeat_count,
                    "start": i + 1,
                    "end": j,
                    "length": j - i
                })

                i = j

            else:
                i += 1

    return {
        "length": length,
        "n_count": counts["N"],
        "n_percentage": round(n_percentage, 2),
        "gc_percentage": round(gc_percentage, 2),
        "shannon_entropy": round(entropy, 3),
        "longest_homopolymer": longest_homopolymer,
        "low_complexity_windows": low_complexity_windows,
        "tandem_repeats": tandem_repeats
    }


# =========================================================
# 2. PDF SCIENTIFIC REPORT
# =========================================================

def generate_pdf_report(
    sequence_id,
    sequence_description,
    length,
    A, T, G, C, N,
    gc_content,
    at_content,
    rna_sequence,
    complement_sequence,
    reverse_complement_sequence,
    forward_frames,
    reverse_frames,
    all_orfs,
    quality_results
):

    buffer = BytesIO()

    doc = SimpleDocTemplate(
        buffer,
        pagesize=A4,
        rightMargin=1.7 * cm,
        leftMargin=1.7 * cm,
        topMargin=1.7 * cm,
        bottomMargin=1.7 * cm,
        title=f"BioInsight DNA Analysis - {sequence_id}",
        author="BioInsight"
    )

    styles = getSampleStyleSheet()

    title_style = ParagraphStyle(
        "BioInsightTitle",
        parent=styles["Title"],
        alignment=TA_CENTER,
        textColor=colors.HexColor("#176B87"),
        fontSize=19,
        leading=24,
        spaceAfter=8
    )

    subtitle_style = ParagraphStyle(
        "BioInsightSubtitle",
        parent=styles["Normal"],
        alignment=TA_CENTER,
        textColor=colors.HexColor("#555555"),
        fontSize=9,
        spaceAfter=18
    )

    heading_style = ParagraphStyle(
        "BioInsightHeading",
        parent=styles["Heading2"],
        textColor=colors.HexColor("#176B87"),
        fontSize=12,
        leading=15,
        spaceBefore=12,
        spaceAfter=7,
        keepWithNext=True
    )

    body_style = ParagraphStyle(
        "BioInsightBody",
        parent=styles["BodyText"],
        fontSize=8,
        leading=11,
        spaceAfter=4,
        wordWrap="CJK"
    )

    sequence_style = ParagraphStyle(
        "BioInsightSequence",
        parent=body_style,
        fontName="Courier",
        fontSize=7,
        leading=9,
        wordWrap="CJK",
        backColor=colors.HexColor("#F3F6F8"),
        borderPadding=5,
        spaceAfter=7
    )

    table_header_style = ParagraphStyle(
        "BioInsightTableHeader",
        parent=body_style,
        textColor=colors.white,
        fontName="Helvetica-Bold"
    )

    story = []

    def make_table(data, widths=None):

        table = Table(
            data,
            colWidths=widths,
            repeatRows=1,
            hAlign="LEFT"
        )

        table.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0),
             colors.HexColor("#176B87")),

            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),

            ("GRID", (0, 0), (-1, -1),
             0.4, colors.HexColor("#B8C4CC")),

            ("ROWBACKGROUNDS", (0, 1), (-1, -1),
             [colors.white, colors.HexColor("#F3F6F8")]),

            ("VALIGN", (0, 0), (-1, -1), "TOP"),

            ("LEFTPADDING", (0, 0), (-1, -1), 6),
            ("RIGHTPADDING", (0, 0), (-1, -1), 6),

            ("TOPPADDING", (0, 0), (-1, -1), 5),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 5),

            ("FONTSIZE", (0, 0), (-1, -1), 8)
        ]))

        return table

    def header_row(*values):

        return [
            Paragraph(escape(str(value)), table_header_style)
            for value in values
        ]

    def add_sequence_section(label, value):

        story.append(
            Paragraph(escape(str(label)), styles["Heading3"])
        )

        safe_value = escape(str(value or ""))

        wrapped = "<br/>".join(
            safe_value[i:i + 70]
            for i in range(0, len(safe_value), 70)
        ) or "No sequence available"

        story.append(
            Paragraph(wrapped, sequence_style)
        )

    # Title
    story.append(
        Paragraph("BioInsight", title_style)
    )

    story.append(
        Paragraph(
            "DNA Sequence Analysis Report",
            subtitle_style
        )
    )

    story.append(
        Paragraph(
            "This report summarizes computational analyses performed "
            "on the provided DNA sequence. Results are computational "
            "outputs and should be interpreted in their biological context.",
            body_style
        )
    )

    # 1. Sample information
    story.append(
        Paragraph("1. Sample Information", heading_style)
    )

    sample_data = [
        header_row("Parameter", "Value"),

        [
            "Sequence ID",
            Paragraph(escape(str(sequence_id)), body_style)
        ],

        [
            "Description",
            Paragraph(escape(str(sequence_description)), body_style)
        ],

        ["Sequence length", f"{length:,} bp"]
    ]

    story.append(
        make_table(sample_data, [4.2 * cm, 12.0 * cm])
    )

    # 2. DNA statistics
    story.append(
        Paragraph("2. DNA Statistics", heading_style)
    )

    stats_data = [
        header_row("Parameter", "Result"),

        ["Adenine (A)", str(A)],
        ["Thymine (T)", str(T)],
        ["Guanine (G)", str(G)],
        ["Cytosine (C)", str(C)],
        ["Ambiguous (N)", str(N)],

        ["GC content", f"{gc_content:.2f}%"],
        ["AT content", f"{at_content:.2f}%"],

        [
            "Canonical bases used for percentages",
            str(A + T + G + C)
        ]
    ]

    story.append(
        make_table(stats_data, [8.0 * cm, 8.2 * cm])
    )

    story.append(
        Paragraph(
            "GC% and AT% are calculated using A, T, G and C only; "
            "ambiguous N bases are excluded from the denominator.",
            body_style
        )
    )

    # 3. Nucleotide distribution chart
    story.append(
        Paragraph("3. Nucleotide Distribution", heading_style)
    )

    chart = Drawing(16.0 * cm, 6.0 * cm)

    chart.add(
        String(
            8.0 * cm,
            5.55 * cm,
            "Nucleotide Composition",
            textAnchor="middle",
            fontSize=10,
            fillColor=colors.HexColor("#333333")
        )
    )

    counts = [A, T, G, C, N]
    labels = ["A", "T", "G", "C", "N"]

    max_count = max(counts) if max(counts) > 0 else 1

    chart.add(
        String(
            0.2 * cm,
            3.0 * cm,
            "Count",
            fontSize=7,
            fillColor=colors.HexColor("#444444")
        )
    )

    for index, (label, count) in enumerate(zip(labels, counts)):

        y = (4.7 - index * 0.85) * cm

        chart.add(
            String(
                1.6 * cm,
                y + 0.12 * cm,
                label,
                fontSize=8
            )
        )

        bar_width = (count / max_count) * 10.5 * cm

        chart.add(
            Rect(
                2.5 * cm,
                y,
                bar_width,
                0.42 * cm,
                fillColor=colors.HexColor("#2A9D8F"),
                strokeColor=None
            )
        )

        chart.add(
            String(
                2.7 * cm + bar_width,
                y + 0.1 * cm,
                str(count),
                fontSize=8
            )
        )

    story.append(chart)

    # 4. Sequence transformations
    story.append(
        Paragraph("4. Sequence Transformations", heading_style)
    )

    add_sequence_section(
        "Transcribed RNA (5' to 3')",
        rna_sequence
    )

    add_sequence_section(
        "Complementary DNA",
        complement_sequence
    )

    add_sequence_section(
        "Reverse-complement DNA",
        reverse_complement_sequence
    )

    # 5. Six-frame translation
    story.append(
        Paragraph("5. Six-Frame Translation", heading_style)
    )

    story.append(
        Paragraph("Forward Strand", styles["Heading3"])
    )

    for frame_name, protein in forward_frames.items():

        add_sequence_section(
            frame_name,
            str(protein)
        )

    story.append(
        Paragraph("Reverse Strand", styles["Heading3"])
    )

    for frame_name, protein in reverse_frames.items():

        add_sequence_section(
            frame_name,
            str(protein)
        )

    # 6. ORF analysis
    story.append(
        Paragraph(
            "6. Open Reading Frame (ORF) Analysis",
            heading_style
        )
    )

    if all_orfs:

        orf_data = [
            header_row(
                "Strand",
                "Frame",
                "Start",
                "End",
                "Length (bp)",
                "Protein"
            )
        ]

        for orf in all_orfs:

            protein = str(orf.get("protein", ""))

            orf_data.append([
                str(orf.get("strand", "")),
                str(orf.get("frame", "")),
                str(orf.get("start", "")),
                str(orf.get("end", "")),
                str(orf.get("length", "")),
                Paragraph(escape(protein), body_style)
            ])

        orf_table = Table(
            orf_data,
            colWidths=[
                1.5 * cm,
                1.5 * cm,
                1.5 * cm,
                1.5 * cm,
                2.0 * cm,
                6.7 * cm
            ],
            repeatRows=1
        )

        orf_table.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0),
             colors.HexColor("#176B87")),

            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),

            ("GRID", (0, 0), (-1, -1),
             0.4, colors.HexColor("#B8C4CC")),

            ("ROWBACKGROUNDS", (0, 1), (-1, -1),
             [colors.white, colors.HexColor("#F3F6F8")]),

            ("VALIGN", (0, 0), (-1, -1), "TOP"),

            ("FONTSIZE", (0, 0), (-1, -1), 7),

            ("LEFTPADDING", (0, 0), (-1, -1), 4),
            ("RIGHTPADDING", (0, 0), (-1, -1), 4),

            ("TOPPADDING", (0, 0), (-1, -1), 5),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 5)
        ]))

        story.append(orf_table)

    else:

        story.append(
            Paragraph(
                "No ORFs were detected using the selected minimum "
                "ORF length.",
                body_style
            )
        )

    # 7. DNA Sequence Quality Control
    story.append(
        Paragraph(
            "7. DNA Sequence Quality Control",
            heading_style
        )
    )

    qc_data = [
        header_row("Quality Parameter", "Result"),

        [
            "Ambiguous Bases (N)",
            str(quality_results["n_count"])
        ],

        [
            "Ambiguous Bases (%)",
            f'{quality_results["n_percentage"]:.2f}%'
        ],

        [
            "GC Content",
            f'{quality_results["gc_percentage"]:.2f}%'
        ],

        [
            "Shannon Entropy",
            f'{quality_results["shannon_entropy"]:.3f} bits'
        ],

        [
            "Longest Homopolymer",
            f'{quality_results["longest_homopolymer"]} bp'
        ],

        [
            "Low Complexity Windows",
            str(len(quality_results["low_complexity_windows"]))
        ],

        [
            "Tandem Repeats",
            str(len(quality_results["tandem_repeats"]))
        ]
    ]

    story.append(
        make_table(qc_data, [8.0 * cm, 8.2 * cm])
    )

    # Low complexity regions
    story.append(
        Paragraph(
            "Low Complexity Regions",
            styles["Heading3"]
        )
    )

    low_complexity = quality_results["low_complexity_windows"]

    if low_complexity:

        low_data = [
            header_row(
                "Start",
                "End",
                "Sequence",
                "Entropy"
            )
        ]

        for item in low_complexity[:100]:

            low_data.append([
                str(item["start"]),
                str(item["end"]),

                Paragraph(
                    escape(item["sequence"]),
                    body_style
                ),

                str(item["entropy"])
            ])

        story.append(
            make_table(
                low_data,
                [
                    2.0 * cm,
                    2.0 * cm,
                    8.0 * cm,
                    3.0 * cm
                ]
            )
        )

        if len(low_complexity) > 100:

            story.append(
                Paragraph(
                    f"Only the first 100 of {len(low_complexity)} "
                    "regions are displayed.",
                    body_style
                )
            )

    else:

        story.append(
            Paragraph(
                "No low-complexity regions detected.",
                body_style
            )
        )

    # Tandem repeat details
    story.append(
        Paragraph(
            "Tandem Repeat Details",
            styles["Heading3"]
        )
    )

    tandem_repeats = quality_results["tandem_repeats"]

    if tandem_repeats:

        repeat_data = [
            header_row(
                "Motif",
                "Copies",
                "Start",
                "End",
                "Length"
            )
        ]

        for item in tandem_repeats[:100]:

            repeat_data.append([
                str(item["motif"]),
                str(item["repeat_count"]),
                str(item["start"]),
                str(item["end"]),
                str(item["length"])
            ])

        story.append(
            make_table(
                repeat_data,
                [
                    2.5 * cm,
                    2.5 * cm,
                    2.5 * cm,
                    2.5 * cm,
                    3.0 * cm
                ]
            )
        )

        if len(tandem_repeats) > 100:

            story.append(
                Paragraph(
                    f"Only the first 100 of {len(tandem_repeats)} "
                    "repeats are displayed.",
                    body_style
                )
            )

    else:

        story.append(
            Paragraph(
                "No tandem repeats detected.",
                body_style
            )
        )

    story.append(Spacer(1, 10))

    story.append(
        Paragraph(
            "<b>Scientific Note:</b> These quality-control metrics "
            "are descriptive computational indicators. They do not "
            "independently establish sequencing accuracy or sample "
            "quality. N percentage is not a Phred quality score; "
            "sequencing-read quality requires appropriate quality-score data.",
            body_style
        )
    )

    # Footer
    def add_footer(canvas, document):

        canvas.saveState()

        canvas.setFont("Helvetica", 8)

        canvas.setFillColor(
            colors.HexColor("#777777")
        )

        canvas.drawString(
            1.7 * cm,
            1.0 * cm,
            "Generated by BioInsight"
        )

        canvas.drawRightString(
            A4[0] - 1.7 * cm,
            1.0 * cm,
            f"Page {document.page}"
        )

        canvas.restoreState()

    doc.build(
        story,
        onFirstPage=add_footer,
        onLaterPages=add_footer
    )

    buffer.seek(0)

    return buffer.getvalue()


# =========================================================
# 3. MAIN DNA ANALYSIS INTERFACE
# =========================================================

def render_dna_analysis():

    st.title("DNA Sequence Analysis")

    st.write(
        "Analyze DNA sequences using BioInsight. "
        "You can upload a FASTA file or enter a DNA sequence manually."
    )

    # -----------------------------------------------------
    # 1. Input method
    # -----------------------------------------------------

    st.subheader("1. DNA Sequence Input")

    input_method = st.radio(
        "Choose your input method:",
        [
            "Upload FASTA File",
            "Enter DNA Sequence Manually"
        ],
        horizontal=True
    )

    sequence_records = []

    if input_method == "Upload FASTA File":

        uploaded_file = st.file_uploader(
            "Upload your FASTA file",
            type=["fasta", "fa", "fna", "txt"]
        )

        if uploaded_file is None:

            st.info(
                "Please upload a FASTA file to continue."
            )

            return

        try:

            fasta_content = uploaded_file.getvalue().decode(
                "utf-8-sig"
            )

            sequence_records = list(
                SeqIO.parse(
                    StringIO(fasta_content),
                    "fasta"
                )
            )

            if not sequence_records:

                st.error(
                    "No valid FASTA records were found."
                )

                return

        except Exception as error:

            st.error(
                f"Error reading FASTA file: {error}"
            )

            return

    else:

        manual_sequence = st.text_area(
            "Enter your DNA sequence:",
            height=150,
            placeholder="Example: ATGCGTACGTAGCTAGCTAG..."
        )

        if not manual_sequence.strip():

            st.info(
                "Enter a DNA sequence to start the analysis."
            )

            return

        manual_sequence = "".join(
            manual_sequence.upper().split()
        )

        manual_record = SeqRecord(
            Seq(manual_sequence),
            id="Manual_DNA_Sequence",
            description="Manually entered DNA sequence"
        )

        sequence_records = [manual_record]

    # -----------------------------------------------------
    # 2. Select sequence
    # -----------------------------------------------------

    st.subheader("2. Select DNA Sequence")

    if len(sequence_records) > 1:

        selected_index = st.selectbox(
            "Choose a sequence:",
            range(len(sequence_records)),

            format_func=lambda i: (
                f"{sequence_records[i].id} "
                f"({len(sequence_records[i].seq)} bp)"
            )
        )

        selected_record = sequence_records[selected_index]

    else:

        selected_record = sequence_records[0]

    sequence_id = selected_record.id

    sequence_description = selected_record.description

    sequence = str(selected_record.seq).upper()

    # -----------------------------------------------------
    # 3. Validate sequence
    # -----------------------------------------------------

    valid_bases = set("ATGCN")

    invalid_bases = set(sequence) - valid_bases

    if invalid_bases:

        st.error(
            "Invalid DNA sequence. "
            f"Invalid characters detected: "
            f"{', '.join(sorted(invalid_bases))}"
        )

        st.info(
            "Allowed characters are A, T, G, C and N."
        )

        return

    if not sequence:

        st.warning(
            "The DNA sequence is empty."
        )

        return

    # -----------------------------------------------------
    # 4. Basic statistics
    # -----------------------------------------------------

    st.subheader("3. DNA Sequence Statistics")

    length = len(sequence)

    A = sequence.count("A")
    T = sequence.count("T")
    G = sequence.count("G")
    C = sequence.count("C")
    N = sequence.count("N")

    canonical_bases = A + T + G + C

    if canonical_bases > 0:

        gc_content = (
            (G + C) / canonical_bases
        ) * 100

        at_content = (
            (A + T) / canonical_bases
        ) * 100

    else:

        gc_content = 0.0
        at_content = 0.0

    col1, col2, col3 = st.columns(3)

    col1.metric(
        "Sequence Length",
        f"{length:,} bp"
    )

    col2.metric(
        "GC Content",
        f"{gc_content:.2f}%"
    )

    col3.metric(
        "AT Content",
        f"{at_content:.2f}%"
    )

    st.markdown("### Nucleotide Counts")

    stats_df = pd.DataFrame({
        "Nucleotide": ["A", "T", "G", "C", "N"],
        "Count": [A, T, G, C, N]
    })

    st.dataframe(
        stats_df,
        use_container_width=True,
        hide_index=True
    )

    # -----------------------------------------------------
    # 5. Nucleotide distribution chart
    # -----------------------------------------------------

    st.markdown("### Nucleotide Distribution")

    fig = px.bar(
        stats_df,
        x="Nucleotide",
        y="Count",
        title="DNA Nucleotide Distribution",
        text="Count"
    )

    fig.update_layout(
        xaxis_title="Nucleotide",
        yaxis_title="Count",
        template="plotly_white"
    )

    st.plotly_chart(
        fig,
        use_container_width=True
    )

    # -----------------------------------------------------
    # 6. Sequence transformations
    # -----------------------------------------------------

    st.subheader("4. DNA Sequence Transformations")

    dna_seq = Seq(sequence)

    rna_sequence = str(
        dna_seq.transcribe()
    )

    complement_sequence = str(
        dna_seq.complement()
    )

    reverse_complement_sequence = str(
        dna_seq.reverse_complement()
    )

    with st.expander("Transcription: DNA → RNA"):

        st.text_area(
            "RNA Sequence",
            rna_sequence,
            height=100
        )

    with st.expander("Complementary DNA"):

        st.text_area(
            "Complement Sequence",
            complement_sequence,
            height=100
        )

    with st.expander("Reverse Complement DNA"):

        st.text_area(
            "Reverse Complement Sequence",
            reverse_complement_sequence,
            height=100
        )

    # -----------------------------------------------------
    # 7. Six-frame translation
    # -----------------------------------------------------

    st.subheader("5. Six-Frame Translation")

    stop_at_stop = st.checkbox(
        "Stop translation at first Stop Codon",
        value=False
    )

    def translate_frame(seq, frame, stop_option):

        frame_sequence = seq[frame:]

        usable_length = len(frame_sequence) - (
            len(frame_sequence) % 3
        )

        frame_sequence = frame_sequence[:usable_length]

        if not frame_sequence:
            return ""

        protein = str(
            Seq(frame_sequence).translate()
        )

        if stop_option and "*" in protein:

            protein = (
                protein.split("*")[0] + "*"
            )

        return protein

    forward_frames = {}
    reverse_frames = {}

    forward_sequence = Seq(sequence)

    reverse_sequence = (
        forward_sequence.reverse_complement()
    )

    for frame in range(3):

        forward_frames[f"+{frame + 1}"] = translate_frame(
            forward_sequence,
            frame,
            stop_at_stop
        )

        reverse_frames[f"-{frame + 1}"] = translate_frame(
            reverse_sequence,
            frame,
            stop_at_stop
        )

    with st.expander("Forward Strand (+)"):

        for frame_name, protein in forward_frames.items():

            st.markdown(
                f"**Frame {frame_name}**"
            )

            st.code(
                protein or "No protein sequence"
            )

    with st.expander("Reverse Strand (-)"):

        for frame_name, protein in reverse_frames.items():

            st.markdown(
                f"**Frame {frame_name}**"
            )

            st.code(
                protein or "No protein sequence"
            )

    # -----------------------------------------------------
    # 8. ORF finder
    # -----------------------------------------------------

    st.subheader(
        "6. Open Reading Frame (ORF) Finder"
    )

    min_orf_length = st.number_input(
        "Minimum ORF length (bp)",
        min_value=3,
        value=30,
        step=3
    )

    all_orfs = []

    start_codon = "ATG"

    stop_codons = {
        "TAA",
        "TAG",
        "TGA"
    }

    def find_orfs_in_sequence(
        seq,
        strand,
        min_length,
        original_length
    ):

        orfs = []

        seq = str(seq)

        for frame in range(3):

            frame_seq = seq[frame:]

            for start in range(
                0,
                len(frame_seq) - 2,
                3
            ):

                codon = frame_seq[start:start + 3]

                if codon != start_codon:
                    continue

                for end in range(
                    start + 3,
                    len(frame_seq) - 2,
                    3
                ):

                    stop_codon = frame_seq[end:end + 3]

                    if stop_codon in stop_codons:

                        orf_sequence = frame_seq[
                            start:end + 3
                        ]

                        orf_length = len(orf_sequence)

                        if orf_length >= min_length:

                            protein = str(
                                Seq(orf_sequence).translate()
                            )

                            if strand == "+":

                                genomic_start = (
                                    frame + start + 1
                                )

                                genomic_end = (
                                    frame + end + 3
                                )

                            else:

                                genomic_start = (
                                    original_length -
                                    (frame + start)
                                )

                                genomic_end = (
                                    original_length -
                                    (frame + end + 2)
                                )

                            orfs.append({
                                "strand": strand,
                                "frame": f"{strand}{frame + 1}",
                                "start": genomic_start,
                                "end": genomic_end,
                                "length": orf_length,
                                "protein": protein
                            })

                        break

        return orfs

    all_orfs.extend(
        find_orfs_in_sequence(
            sequence,
            "+",
            min_orf_length,
            length
        )
    )

    all_orfs.extend(
        find_orfs_in_sequence(
            reverse_complement_sequence,
            "-",
            min_orf_length,
            length
        )
    )

    if all_orfs:

        st.success(
            f"{len(all_orfs)} ORF(s) detected."
        )

        orf_df = pd.DataFrame(all_orfs)

        st.dataframe(
            orf_df,
            use_container_width=True,
            hide_index=True
        )

    else:

        st.warning(
            "No ORFs were detected using the selected minimum length."
        )

        orf_df = pd.DataFrame(
            columns=[
                "strand",
                "frame",
                "start",
                "end",
                "length",
                "protein"
            ]
        )

    # -----------------------------------------------------
    # 9. Sequence information
    # -----------------------------------------------------

    st.subheader("7. Sequence Information")

    st.write(
        f"**Sequence ID:** {sequence_id}"
    )

    st.write(
        f"**Description:** {sequence_description}"
    )

    st.write(
        f"**Length:** {length} bp"
    )

    # -----------------------------------------------------
    # 10. DNA sequence quality control
    # -----------------------------------------------------

    st.subheader(
        "8. DNA Sequence Quality Control"
    )

    quality_results = calculate_dna_quality(sequence)

    st.markdown("### Quality Metrics")

    qc_col1, qc_col2, qc_col3 = st.columns(3)

    qc_col1.metric(
        "Ambiguous Bases (N)",
        f"{quality_results['n_percentage']:.2f}%"
    )

    qc_col2.metric(
        "Shannon Entropy",
        f"{quality_results['shannon_entropy']:.3f} bits"
    )

    qc_col3.metric(
        "Longest Homopolymer",
        f"{quality_results['longest_homopolymer']} bp"
    )

    st.markdown("### Low Complexity Regions")

    low_complexity = quality_results[
        "low_complexity_windows"
    ]

    if low_complexity:

        low_complexity_df = pd.DataFrame(
            low_complexity
        )

        st.warning(
            f"{len(low_complexity)} "
            "low-complexity window(s) detected."
        )

        st.dataframe(
            low_complexity_df,
            use_container_width=True,
            hide_index=True
        )

    else:

        st.success(
            "No low-complexity windows detected."
        )

    st.markdown("### Tandem Repeats")

    tandem_repeats = quality_results[
        "tandem_repeats"
    ]

    if tandem_repeats:

        tandem_df = pd.DataFrame(
            tandem_repeats
        )

        st.warning(
            f"{len(tandem_repeats)} tandem repeat(s) detected."
        )

        st.dataframe(
            tandem_df,
            use_container_width=True,
            hide_index=True
        )

    else:

        st.success(
            "No tandem repeats detected."
        )

    st.caption(
        "These are descriptive sequence-composition indicators. "
        "They are not Phred sequencing quality scores."
    )

    # -----------------------------------------------------
    # 11. Export results
    # -----------------------------------------------------

    st.subheader("9. Export Results")

    csv_buffer = stats_df.to_csv(
        index=False
    ).encode("utf-8")

    st.download_button(
        label="Download DNA Statistics (CSV)",
        data=csv_buffer,
        file_name="DNA_statistics.csv",
        mime="text/csv"
    )

    # Original sequence FASTA
    fasta_buffer = StringIO()

    SeqIO.write(
        [selected_record],
        fasta_buffer,
        "fasta"
    )

    st.download_button(
        label="Download Original DNA Sequence (FASTA)",
        data=fasta_buffer.getvalue(),
        file_name=f"{sequence_id}.fasta",
        mime="text/plain"
    )

    # ORF CSV
    if not orf_df.empty:

        orf_csv = orf_df.to_csv(
            index=False
        ).encode("utf-8")

        st.download_button(
            label="Download ORF Results (CSV)",
            data=orf_csv,
            file_name="ORF_results.csv",
            mime="text/csv"
        )

    # -----------------------------------------------------
    # 12. PDF scientific report
    # -----------------------------------------------------

    st.markdown("---")

    st.markdown(
        "### Complete Scientific Report"
    )

    try:

        pdf_data = generate_pdf_report(
            sequence_id=sequence_id,
            sequence_description=sequence_description,
            length=length,
            A=A,
            T=T,
            G=G,
            C=C,
            N=N,
            gc_content=gc_content,
            at_content=at_content,
            rna_sequence=rna_sequence,
            complement_sequence=complement_sequence,
            reverse_complement_sequence=reverse_complement_sequence,
            forward_frames=forward_frames,
            reverse_frames=reverse_frames,
            all_orfs=all_orfs,
            quality_results=quality_results
        )

        st.download_button(
            label="Download Complete Scientific Report (PDF)",
            data=pdf_data,
            file_name=f"{sequence_id}_DNA_Analysis_Report.pdf",
            mime="application/pdf"
        )

    except Exception as error:

        st.error(
            f"Could not generate PDF report: {error}"
        )


import streamlit as st
import plotly.express as px
import pandas as pd
import math

from Bio.Seq import Seq
from Bio import SeqIO

from io import StringIO, BytesIO
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import (
    getSampleStyleSheet,
    ParagraphStyle
)
from reportlab.lib.enums import TA_CENTER
from reportlab.platypus import (
    SimpleDocTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
    LongTable
)
from reportlab.graphics.shapes import Drawing
from reportlab.graphics.charts.barcharts import VerticalBarChart


# =====================================================
# 1. RNA VALIDATION
# =====================================================

def validate_rna(sequence):

    sequence = "".join(str(sequence).upper().split())

    invalid = set(sequence) - set("AUGCN")

    if not sequence:
        return False, {"Empty sequence"}

    if invalid:
        return False, invalid

    return True, None


# =====================================================
# 2. RNA STATISTICS
# =====================================================

def calculate_rna_statistics(sequence):

    sequence = "".join(str(sequence).upper().split())

    counts = {
        base: sequence.count(base)
        for base in "AUGCN"
    }

    canonical = (
        counts["A"] +
        counts["U"] +
        counts["G"] +
        counts["C"]
    )

    gc_content = (
        ((counts["G"] + counts["C"]) / canonical) * 100
        if canonical else 0
    )

    au_content = (
        ((counts["A"] + counts["U"]) / canonical) * 100
        if canonical else 0
    )

    return {
        "Length": len(sequence),
        "A": counts["A"],
        "U": counts["U"],
        "G": counts["G"],
        "C": counts["C"],
        "N": counts["N"],
        "GC Content (%)": round(gc_content, 2),
        "AU Content (%)": round(au_content, 2)
    }


# =====================================================
# 3. RNA SEQUENCE QUALITY CONTROL
# =====================================================

def calculate_rna_quality(sequence):

    sequence = "".join(str(sequence).upper().split())

    length = len(sequence)

    if length == 0:
        return None

    counts = {
        base: sequence.count(base)
        for base in "AUGCN"
    }

    n_percentage = (counts["N"] / length) * 100

    canonical_count = (
        counts["A"] +
        counts["U"] +
        counts["G"] +
        counts["C"]
    )

    gc_percentage = (
        ((counts["G"] + counts["C"]) / canonical_count) * 100
        if canonical_count else 0
    )

    # Shannon Entropy

    entropy = 0

    if canonical_count:

        for base in "AUGC":

            count = counts[base]

            if count > 0:

                probability = count / canonical_count

                entropy -= probability * math.log2(probability)

    # Longest Homopolymer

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

    # Low Complexity Windows

    window_size = 20

    low_complexity_windows = []

    if length >= window_size:

        for start in range(length - window_size + 1):

            window = sequence[start:start + window_size]

            if "N" in window:
                continue

            window_entropy = 0

            for base in "AUGC":

                count = window.count(base)

                if count > 0:

                    probability = count / window_size

                    window_entropy -= (
                        probability * math.log2(probability)
                    )

            if window_entropy < 1.2:

                low_complexity_windows.append({
                    "Start": start + 1,
                    "End": start + window_size,
                    "Sequence": window,
                    "Entropy": round(window_entropy, 3)
                })

    # Tandem Repeats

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
                    "Motif": motif,
                    "Repeat Count": repeat_count,
                    "Start": i + 1,
                    "End": j,
                    "Length": j - i
                })

                i = j

            else:

                i += 1

    return {
        "Length": length,
        "N Count": counts["N"],
        "N Percentage": round(n_percentage, 2),
        "GC Percentage": round(gc_percentage, 2),
        "Shannon Entropy": round(entropy, 3),
        "Longest Homopolymer": longest_homopolymer,
        "Low Complexity Windows": low_complexity_windows,
        "Tandem Repeats": tandem_repeats
    }


# =====================================================
# 4. RNA TRANSLATION
# =====================================================

def translate_rna(sequence, frame=0, stop_at_stop=False):

    sequence = "".join(str(sequence).upper().split())

    coding_sequence = sequence[frame:]

    usable_length = (len(coding_sequence) // 3) * 3

    coding_sequence = coding_sequence[:usable_length]

    if not coding_sequence:
        return ""

    protein = str(
        Seq(coding_sequence).translate()
    )

    if stop_at_stop and "*" in protein:

        protein = protein.split("*")[0] + "*"

    return protein


# =====================================================
# 5. RNA ORF FINDER
# =====================================================

def find_rna_orfs(sequence, min_length=9):

    sequence = "".join(str(sequence).upper().split())

    results = []

    stop_codons = {"UAA", "UAG", "UGA"}

    for frame in range(3):

        for start in range(frame, len(sequence) - 2, 3):

            codon = sequence[start:start + 3]

            if codon != "AUG":
                continue

            for end in range(start + 3, len(sequence) - 2, 3):

                stop = sequence[end:end + 3]

                if stop in stop_codons:

                    orf_sequence = sequence[start:end + 3]

                    if len(orf_sequence) >= min_length:

                        results.append({
                            "Frame": f"+{frame + 1}",
                            "Start": start + 1,
                            "End": end + 3,
                            "Length": len(orf_sequence),
                            "Protein": str(
                                Seq(orf_sequence).translate()
                            )
                        })

                    break

    return results


# =====================================================
# 6. PDF REPORT GENERATOR
# =====================================================

def generate_rna_pdf_report(
    sequence_name,
    sequence,
    stats,
    translations,
    orfs,
    quality_results
):

    buffer = BytesIO()

    doc = SimpleDocTemplate(
        buffer,
        pagesize=A4,
        rightMargin=40,
        leftMargin=40,
        topMargin=45,
        bottomMargin=45
    )

    styles = getSampleStyleSheet()

    title_style = ParagraphStyle(
        "RNAReportTitle",
        parent=styles["Title"],
        alignment=TA_CENTER,
        textColor=colors.HexColor("#174A72"),
        fontSize=20,
        spaceAfter=15
    )

    heading_style = ParagraphStyle(
        "RNASectionHeading",
        parent=styles["Heading2"],
        textColor=colors.HexColor("#174A72"),
        spaceBefore=12,
        spaceAfter=8
    )

    normal_style = styles["BodyText"]

    sequence_style = ParagraphStyle(
        "RNASequenceStyle",
        parent=normal_style,
        fontName="Courier",
        fontSize=7,
        leading=10,
        wordWrap="CJK"
    )

    story = []

    # Report Title

    story.append(
        Paragraph(
            "BioInsight - RNA Analysis Report",
            title_style
        )
    )

    story.append(
        Paragraph(
            f"<b>Sequence Name:</b> {escape(str(sequence_name))}",
            normal_style
        )
    )

    story.append(
        Paragraph(
            f"<b>Sequence Length:</b> {len(sequence)} nt",
            normal_style
        )
    )

    story.append(Spacer(1, 15))

    # RNA Statistics

    story.append(
        Paragraph("1. RNA Statistics", heading_style)
    )

    stats_data = [["Parameter", "Value"]]

    for key, value in stats.items():

        stats_data.append([
            str(key),
            str(value)
        ])

    stats_table = Table(
        stats_data,
        colWidths=[250, 200],
        repeatRows=1
    )

    stats_table.setStyle(
        TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0),
             colors.HexColor("#174A72")),
            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
            ("PADDING", (0, 0), (-1, -1), 7),
            ("VALIGN", (0, 0), (-1, -1), "MIDDLE")
        ])
    )

    story.append(stats_table)

    story.append(Spacer(1, 15))

    # Nucleotide Distribution Chart

    story.append(
        Paragraph("2. Nucleotide Distribution", heading_style)
    )

    drawing = Drawing(450, 220)

    chart = VerticalBarChart()

    chart.x = 45
    chart.y = 35
    chart.width = 350
    chart.height = 150

    chart.data = [[
        stats["A"],
        stats["U"],
        stats["G"],
        stats["C"],
        stats["N"]
    ]]

    chart.categoryAxis.categoryNames = [
        "A", "U", "G", "C", "N"
    ]

    maximum = max(
        stats["A"],
        stats["U"],
        stats["G"],
        stats["C"],
        stats["N"]
    )

    chart.valueAxis.valueMin = 0

    chart.valueAxis.valueMax = max(1, maximum * 1.2)

    chart.valueAxis.valueStep = max(
        1,
        int(chart.valueAxis.valueMax / 5)
    )

    chart.bars[0].fillColor = colors.HexColor("#2796C8")

    drawing.add(chart)

    story.append(drawing)

    story.append(Spacer(1, 15))

    # RNA Sequence

    story.append(
        Paragraph("3. RNA Sequence", heading_style)
    )

    sequence_chunks = [
        escape(sequence[i:i + 60])
        for i in range(0, len(sequence), 60)
    ]

    sequence_text = "<br/>".join(sequence_chunks)

    story.append(
        Paragraph(sequence_text, sequence_style)
    )

    story.append(Spacer(1, 15))

    # RNA Translation

    story.append(
        Paragraph("4. RNA Translation", heading_style)
    )

    translation_data = [
        ["Reading Frame", "Protein Sequence"]
    ]

    for item in translations:

        translation_data.append([
            item["Frame"],
            Paragraph(
                escape(item["Protein"] or "No complete codon"),
                sequence_style
            )
        ])

    translation_table = Table(
        translation_data,
        colWidths=[100, 350],
        repeatRows=1
    )

    translation_table.setStyle(
        TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0),
             colors.HexColor("#174A72")),
            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
            ("PADDING", (0, 0), (-1, -1), 6),
            ("VALIGN", (0, 0), (-1, -1), "TOP")
        ])
    )

    story.append(translation_table)

    story.append(Spacer(1, 15))

    # ORF Analysis

    story.append(
        Paragraph("5. RNA ORF Analysis", heading_style)
    )

    if orfs:

        orf_data = [[
            "Frame",
            "Start",
            "End",
            "Length",
            "Protein"
        ]]

        for item in orfs:

            orf_data.append([
                item["Frame"],
                str(item["Start"]),
                str(item["End"]),
                str(item["Length"]),
                Paragraph(
                    escape(item["Protein"]),
                    sequence_style
                )
            ])

        orf_table = LongTable(
            orf_data,
            colWidths=[55, 55, 55, 55, 230],
            repeatRows=1
        )

        orf_table.setStyle(
            TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0),
                 colors.HexColor("#174A72")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
                ("PADDING", (0, 0), (-1, -1), 5),
                ("FONTSIZE", (0, 0), (-1, -1), 8),
                ("VALIGN", (0, 0), (-1, -1), "TOP")
            ])
        )

        story.append(orf_table)

    else:

        story.append(
            Paragraph(
                "No candidate ORFs detected.",
                normal_style
            )
        )

    story.append(Spacer(1, 15))

    # Quality Control

    story.append(
        Paragraph(
            "6. RNA Sequence Quality Control",
            heading_style
        )
    )

    quality_data = [
        ["Quality Parameter", "Value"],
        ["N Count", str(quality_results["N Count"])],
        ["N Percentage", f'{quality_results["N Percentage"]}%'],
        ["GC Percentage", f'{quality_results["GC Percentage"]}%'],
        ["Shannon Entropy", str(quality_results["Shannon Entropy"])],
        [
            "Longest Homopolymer",
            str(quality_results["Longest Homopolymer"])
        ]
    ]

    quality_table = Table(
        quality_data,
        colWidths=[250, 200],
        repeatRows=1
    )

    quality_table.setStyle(
        TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0),
             colors.HexColor("#174A72")),
            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
            ("PADDING", (0, 0), (-1, -1), 7)
        ])
    )

    story.append(quality_table)

    story.append(Spacer(1, 12))

    # Low Complexity Regions

    story.append(
        Paragraph("7. Low Complexity Regions", heading_style)
    )

    low_complexity = quality_results["Low Complexity Windows"]

    if low_complexity:

        low_data = [
            ["Start", "End", "Sequence", "Entropy"]
        ]

        for item in low_complexity[:100]:

            low_data.append([
                str(item["Start"]),
                str(item["End"]),
                item["Sequence"],
                str(item["Entropy"])
            ])

        low_table = LongTable(
            low_data,
            colWidths=[65, 65, 250, 70],
            repeatRows=1
        )

        low_table.setStyle(
            TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0),
                 colors.HexColor("#174A72")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("GRID", (0, 0), (-1, -1), 0.4, colors.grey),
                ("FONTSIZE", (0, 0), (-1, -1), 7),
                ("PADDING", (0, 0), (-1, -1), 5)
            ])
        )

        story.append(low_table)

        if len(low_complexity) > 100:

            story.append(
                Paragraph(
                    "Only the first 100 regions are displayed.",
                    normal_style
                )
            )

    else:

        story.append(
            Paragraph(
                "No low-complexity regions detected.",
                normal_style
            )
        )

    story.append(Spacer(1, 15))

    # Tandem Repeats

    story.append(
        Paragraph("8. Tandem Repeats", heading_style)
    )

    repeats = quality_results["Tandem Repeats"]

    if repeats:

        repeat_data = [[
            "Motif",
            "Repeat Count",
            "Start",
            "End",
            "Length"
        ]]

        for item in repeats[:100]:

            repeat_data.append([
                item["Motif"],
                str(item["Repeat Count"]),
                str(item["Start"]),
                str(item["End"]),
                str(item["Length"])
            ])

        repeat_table = LongTable(
            repeat_data,
            colWidths=[80, 90, 80, 80, 80],
            repeatRows=1
        )

        repeat_table.setStyle(
            TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0),
                 colors.HexColor("#174A72")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("GRID", (0, 0), (-1, -1), 0.4, colors.grey),
                ("FONTSIZE", (0, 0), (-1, -1), 7),
                ("PADDING", (0, 0), (-1, -1), 5)
            ])
        )

        story.append(repeat_table)

        if len(repeats) > 100:

            story.append(
                Paragraph(
                    "Only the first 100 repeat records are displayed.",
                    normal_style
                )
            )

    else:

        story.append(
            Paragraph(
                "No tandem repeats detected.",
                normal_style
            )
        )

    story.append(Spacer(1, 15))

    # Scientific Note

    story.append(
        Paragraph(
            "<b>Scientific Note:</b> Sequence composition, entropy, "
            "homopolymer, low-complexity and repeat indicators are "
            "descriptive metrics. They do not measure sequencing "
            "accuracy or replace Phred quality scores. Predicted "
            "ORFs are candidates and do not establish functional "
            "transcripts.",
            normal_style
        )
    )

    # Footer

    def add_page_number(canvas, document):

        canvas.saveState()

        canvas.setFont("Helvetica", 8)

        canvas.drawString(
            40,
            25,
            "BioInsight - RNA Analysis"
        )

        canvas.drawRightString(
            A4[0] - 40,
            25,
            f"Page {document.page}"
        )

        canvas.restoreState()

    doc.build(
        story,
        onFirstPage=add_page_number,
        onLaterPages=add_page_number
    )

    buffer.seek(0)

    return buffer


# =====================================================
# 7. RNA ANALYSIS INTERFACE
# =====================================================

def render_rna_analysis():

    st.title("🧬 RNA Analysis")

    st.write(
        "Analyze RNA sequences, calculate nucleotide statistics, "
        "translate RNA into proteins and identify candidate ORFs."
    )

    st.divider()

    # RNA Input

    st.subheader("1. RNA Sequence Input")

    input_method = st.radio(
        "Choose input method",
        ["Manual Input", "Upload FASTA"],
        horizontal=True
    )

    sequence = ""

    sequence_name = "Manual RNA Sequence"

    if input_method == "Manual Input":

        sequence = st.text_area(
            "Enter RNA sequence",
            height=150,
            placeholder="AUGGCUACGUAA..."
        )

    else:

        uploaded_file = st.file_uploader(
            "Upload RNA FASTA file",
            type=["fasta", "fa", "txt"]
        )

        if uploaded_file is not None:

            try:

                content = uploaded_file.getvalue().decode("utf-8")

                records = list(
                    SeqIO.parse(
                        StringIO(content),
                        "fasta"
                    )
                )

                if records:

                    names = [
                        record.id for record in records
                    ]

                    selected = st.selectbox(
                        "Select RNA sequence",
                        names
                    )

                    record = next(
                        r for r in records
                        if r.id == selected
                    )

                    sequence = str(record.seq)

                    sequence_name = record.id

                else:

                    st.error("No FASTA records found.")

            except Exception as error:

                st.error(
                    f"File reading error: {error}"
                )

    # Process Sequence

    if sequence:

        sequence = "".join(sequence.upper().split())

        is_valid, invalid_bases = validate_rna(sequence)

        if not is_valid:

            st.error(
                f"Invalid RNA sequence: {invalid_bases}"
            )

            return

        st.success("Valid RNA sequence.")

        st.divider()

        # RNA Statistics

        st.subheader("2. RNA Statistics")

        stats = calculate_rna_statistics(sequence)

        col1, col2, col3 = st.columns(3)

        col1.metric(
            "RNA Length",
            stats["Length"]
        )

        col2.metric(
            "GC Content",
            f'{stats["GC Content (%)"]}%'
        )

        col3.metric(
            "N Bases",
            stats["N"]
        )

        st.dataframe(
            pd.DataFrame(
                list(stats.items()),
                columns=["Parameter", "Value"]
            ),
            use_container_width=True,
            hide_index=True
        )

        st.divider()

        # Nucleotide Distribution

        st.subheader("3. Nucleotide Distribution")

        chart_data = pd.DataFrame({
            "Nucleotide": ["A", "U", "G", "C", "N"],
            "Count": [
                stats["A"],
                stats["U"],
                stats["G"],
                stats["C"],
                stats["N"]
            ]
        })

        fig = px.bar(
            chart_data,
            x="Nucleotide",
            y="Count",
            title="RNA Nucleotide Distribution",
            text="Count"
        )

        st.plotly_chart(
            fig,
            use_container_width=True
        )

        st.divider()

        # Translation

        st.subheader("4. RNA Translation")

        stop_at_stop = st.checkbox(
            "Stop translation at first Stop Codon",
            value=True
        )

        translations = []

        for frame in range(3):

            protein = translate_rna(
                sequence,
                frame,
                stop_at_stop
            )

            translations.append({
                "Frame": f"+{frame + 1}",
                "Protein": protein
            })

            st.write(
                f"**Reading Frame +{frame + 1}**"
            )

            st.code(
                protein if protein else "No complete codon"
            )

        st.divider()

        # ORF Finder

        st.subheader("5. RNA ORF Finder")

        min_length = st.number_input(
            "Minimum ORF length (nt)",
            min_value=6,
            value=9,
            step=3
        )

        orfs = find_rna_orfs(
            sequence,
            min_length
        )

        if orfs:

            st.success(
                f"{len(orfs)} candidate ORF(s) detected."
            )

            st.dataframe(
                pd.DataFrame(orfs),
                use_container_width=True,
                hide_index=True
            )

        else:

            st.info(
                "No candidate ORFs detected."
            )

        st.divider()

        # Quality Control

        st.subheader(
            "6. RNA Sequence Quality Control"
        )

        quality_results = calculate_rna_quality(sequence)

        st.markdown("### Quality Summary")

        col1, col2, col3 = st.columns(3)

        col1.metric(
            "N Percentage",
            f'{quality_results["N Percentage"]}%'
        )

        col2.metric(
            "Shannon Entropy",
            quality_results["Shannon Entropy"]
        )

        col3.metric(
            "Longest Homopolymer",
            quality_results["Longest Homopolymer"]
        )

        col4, col5 = st.columns(2)

        col4.metric(
            "GC Percentage",
            f'{quality_results["GC Percentage"]}%'
        )

        col5.metric(
            "Total N Bases",
            quality_results["N Count"]
        )

        # Low Complexity

        st.markdown("### Low Complexity Regions")

        low_complexity = quality_results[
            "Low Complexity Windows"
        ]

        if low_complexity:

            st.warning(
                f"{len(low_complexity)} low-complexity "
                "window(s) detected."
            )

            st.dataframe(
                pd.DataFrame(low_complexity),
                use_container_width=True,
                hide_index=True
            )

        else:

            st.success(
                "No low-complexity windows detected."
            )

        # Tandem Repeats

        st.markdown("### Tandem Repeats")

        tandem_repeats = quality_results[
            "Tandem Repeats"
        ]

        if tandem_repeats:

            st.info(
                f"{len(tandem_repeats)} tandem repeat(s) detected."
            )

            st.dataframe(
                pd.DataFrame(tandem_repeats),
                use_container_width=True,
                hide_index=True
            )

        else:

            st.success(
                "No tandem repeats detected."
            )

        st.caption(
            "These are descriptive sequence-composition indicators. "
            "They do not measure sequencing accuracy or replace "
            "Phred quality scores."
        )

        st.divider()

        # Export Results

        st.subheader("7. Export Results")

        # Statistics CSV

        csv_data = pd.DataFrame(
            list(stats.items()),
            columns=["Parameter", "Value"]
        ).to_csv(
            index=False
        ).encode("utf-8-sig")

        st.download_button(
            "Download RNA Statistics CSV",
            data=csv_data,
            file_name="rna_statistics.csv",
            mime="text/csv"
        )

        # FASTA Download

        fasta_data = (
            f">{sequence_name}\n{sequence}\n"
        )

        st.download_button(
            "Download RNA FASTA",
            data=fasta_data,
            file_name="rna_sequence.fasta",
            mime="text/plain"
        )

        # ORF CSV

        if orfs:

            orf_csv = pd.DataFrame(
                orfs
            ).to_csv(
                index=False
            ).encode("utf-8-sig")

            st.download_button(
                "Download ORF Results CSV",
                data=orf_csv,
                file_name="rna_orfs.csv",
                mime="text/csv"
            )

        # PDF Report

        try:

            pdf_file = generate_rna_pdf_report(
                sequence_name=sequence_name,
                sequence=sequence,
                stats=stats,
                translations=translations,
                orfs=orfs,
                quality_results=quality_results
            )

            st.download_button(
                label="Download RNA Scientific PDF Report",
                data=pdf_file,
                file_name="BioInsight_RNA_Analysis_Report.pdf",
                mime="application/pdf"
            )

        except Exception as error:

            st.error(
                f"PDF generation error: {error}"
            )


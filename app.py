
import streamlit as st


# ==========================================
# 1. Page Configuration
# ==========================================

st.set_page_config(
    page_title="BioInsight | Bioinformatics Platform",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)


# ==========================================
# 2. Import Analysis Modules
# ==========================================

from modules.phylogenetic_analysis import render_phylogenetic_analysis
from modules.multiple_sequence_alignment import render_multiple_sequence_alignment
from modules.sequence_alignment import render_sequence_alignment
from modules.ncbi_integration import render_ncbi_integration
from modules.blast_analysis import render_blast_analysis
from modules.fasta_tools import render_fasta_tools

from modules.dna_analysis import render_dna_analysis
from modules.rna_analysis import render_rna_analysis
from modules.protein_analysis import render_protein_analysis


# ==========================================
# 3. BioInsight Theme
# ==========================================

st.markdown(
    """
    <style>

    /* ---------- Main Application ---------- */

    .stApp {
        background-color: #0B1120;
        color: #E5E7EB;
    }

    [data-testid="stHeader"] {
        background-color: rgba(11, 17, 32, 0.95);
    }

    .main .block-container {
        padding-top: 2rem;
        padding-bottom: 3rem;
        max-width: 1450px;
    }

    /* ---------- Sidebar ---------- */

    [data-testid="stSidebar"] {
        background-color: #101827;
        border-right: 1px solid #263449;
    }

    [data-testid="stSidebar"] > div:first-child {
        padding-top: 1.5rem;
    }

    [data-testid="stSidebar"] [data-testid="stMarkdownContainer"] p {
        color: #94A3B8;
    }

    [data-testid="stSidebar"] label {
        color: #CBD5E1 !important;
        font-size: 0.94rem !important;
    }

    [data-testid="stSidebar"] [role="radiogroup"] {
        gap: 0.35rem;
    }

    [data-testid="stSidebar"] [role="radio"] {
        background-color: transparent;
        border-radius: 8px;
        padding: 0.55rem 0.7rem;
        transition: background-color 0.2s ease;
    }

    [data-testid="stSidebar"] [role="radio"]:hover {
        background-color: #1E293B;
    }

    [data-testid="stSidebar"] [role="radio"] p {
        color: #CBD5E1 !important;
    }

    /* ---------- Typography ---------- */

    h1, h2, h3, h4 {
        color: #F1F5F9 !important;
        letter-spacing: -0.4px;
    }

    p, li {
        color: #CBD5E1;
    }

    [data-testid="stCaptionContainer"] {
        color: #94A3B8;
    }

    /* ---------- Buttons ---------- */

    .stButton > button,
    .stDownloadButton > button {
        background-color: #0F766E;
        color: #FFFFFF;
        border: 1px solid #14B8A6;
        border-radius: 8px;
        padding: 0.48rem 1rem;
        font-weight: 600;
        transition: all 0.2s ease;
    }

    .stButton > button:hover,
    .stDownloadButton > button:hover {
        background-color: #115E59;
        border-color: #2DD4BF;
        color: #FFFFFF;
    }

    /* ---------- Inputs ---------- */

    .stTextInput input,
    .stTextArea textarea,
    .stNumberInput input {
        background-color: #111C2E !important;
        color: #E2E8F0 !important;
        border: 1px solid #334155 !important;
        border-radius: 8px !important;
    }

    [data-baseweb="select"] > div {
        background-color: #111C2E;
        border-color: #334155;
        color: #E2E8F0;
    }

    [data-testid="stFileUploader"] {
        background-color: #111C2E;
        border: 1px dashed #475569;
        border-radius: 10px;
        padding: 0.6rem;
    }

    /* ---------- Containers and Cards ---------- */

    [data-testid="stMetric"] {
        background-color: #111C2E;
        border: 1px solid #263449;
        border-radius: 10px;
        padding: 1rem;
    }

    [data-testid="stMetricLabel"] {
        color: #94A3B8;
    }

    [data-testid="stMetricValue"] {
        color: #5EEAD4;
    }

    [data-testid="stExpander"] {
        background-color: #111C2E;
        border: 1px solid #263449;
        border-radius: 9px;
    }

    /* ---------- Dataframes ---------- */

    [data-testid="stDataFrame"] {
        border: 1px solid #263449;
        border-radius: 9px;
        overflow: hidden;
    }

    /* ---------- Tabs ---------- */

    .stTabs [data-baseweb="tab-list"] {
        gap: 0.5rem;
        border-bottom: 1px solid #334155;
    }

    .stTabs [data-baseweb="tab"] {
        color: #94A3B8;
    }

    .stTabs [aria-selected="true"] {
        color: #5EEAD4 !important;
        border-bottom-color: #14B8A6 !important;
    }

    /* ---------- Alerts ---------- */

    [data-testid="stAlert"] {
        border-radius: 9px;
    }

    /* ---------- Home Dashboard ---------- */

    .hero {
        background: linear-gradient(120deg, #142238 0%, #102D3B 100%);
        border: 1px solid #28505A;
        border-radius: 16px;
        padding: 2.2rem;
        margin-bottom: 1.5rem;
    }

    .hero-tag {
        color: #5EEAD4;
        font-size: 0.78rem;
        font-weight: 700;
        letter-spacing: 2px;
        text-transform: uppercase;
        margin-bottom: 0.8rem;
    }

    .hero-title {
        color: #F8FAFC;
        font-size: 2.4rem;
        font-weight: 750;
        line-height: 1.2;
        margin-bottom: 0.7rem;
    }

    .hero-description {
        color: #B6C5D6;
        font-size: 1.02rem;
        line-height: 1.7;
        max-width: 720px;
    }

    .section-label {
        color: #5EEAD4;
        font-size: 0.76rem;
        font-weight: 700;
        letter-spacing: 1.5px;
        text-transform: uppercase;
        margin-top: 1.8rem;
        margin-bottom: 0.5rem;
    }

    .module-card {
        background-color: #111C2E;
        border: 1px solid #263449;
        border-radius: 12px;
        padding: 1.15rem;
        min-height: 145px;
        margin-bottom: 0.9rem;
        transition: border-color 0.2s ease,
                    transform 0.2s ease;
    }

    .module-card:hover {
        border-color: #14B8A6;
        transform: translateY(-2px);
    }

    .module-icon {
        font-size: 1.45rem;
        margin-bottom: 0.65rem;
    }

    .module-title {
        color: #F1F5F9;
        font-size: 1rem;
        font-weight: 650;
        margin-bottom: 0.4rem;
    }

    .module-description {
        color: #94A3B8;
        font-size: 0.84rem;
        line-height: 1.5;
    }

    .home-footer {
        border-top: 1px solid #263449;
        margin-top: 2rem;
        padding-top: 1rem;
        color: #64748B;
        font-size: 0.8rem;
    }

    /* ---------- Scrollbar ---------- */

    ::-webkit-scrollbar {
        width: 8px;
        height: 8px;
    }

    ::-webkit-scrollbar-track {
        background: #0B1120;
    }

    ::-webkit-scrollbar-thumb {
        background: #334155;
        border-radius: 8px;
    }

    ::-webkit-scrollbar-thumb:hover {
        background: #0F766E;
    }

    </style>
    """,
    unsafe_allow_html=True
)


# ==========================================
# 4. Application Navigation
# ==========================================

MODULES = {
    "DNA Analysis": {
        "icon": "🧬",
        "description": "DNA composition, translation, ORF detection and sequence quality analysis."
    },
    "RNA Analysis": {
        "icon": "🧫",
        "description": "RNA sequence analysis, translation and open reading frame detection."
    },
    "Protein Analysis": {
        "icon": "🧪",
        "description": "Protein properties, molecular weight, pI, hydrophobicity and motifs."
    },
    "FASTA Tools": {
        "icon": "📄",
        "description": "FASTA parsing, sequence inspection, filtering and extraction."
    },
    "NCBI Integration": {
        "icon": "🌐",
        "description": "Retrieve biological sequence records and metadata from NCBI."
    },
    "BLAST Analysis": {
        "icon": "🔎",
        "description": "Search biological sequence similarity using NCBI BLAST."
    },
    "Sequence Alignment": {
        "icon": "↔️",
        "description": "Perform pairwise global and local sequence alignment."
    },
    "Multiple Sequence Alignment": {
        "icon": "🧬",
        "description": "Align multiple DNA or protein sequences using MAFFT."
    },
    "Phylogenetic Analysis": {
        "icon": "🌳",
        "description": "Build phylogenetic trees, calculate bootstrap support and explore distances."
    }
}

PAGE_OPTIONS = [
    "Home",
    "DNA Analysis",
    "RNA Analysis",
    "Protein Analysis",
    "FASTA Tools",
    "NCBI Integration",
    "BLAST Analysis",
    "Sequence Alignment",
    "Multiple Sequence Alignment",
    "Phylogenetic Analysis"
]


# ==========================================
# 5. Sidebar
# ==========================================

with st.sidebar:

    st.markdown(
        """
        <div style="padding: 0.3rem 0 1.2rem 0;">
            <div style="
                color: #5EEAD4;
                font-size: 1.65rem;
                font-weight: 800;
                letter-spacing: -0.8px;">
                🧬 BioInsight
            </div>
            <div style="
                color: #94A3B8;
                font-size: 0.78rem;
                margin-top: 0.25rem;">
                BIOINFORMATICS PLATFORM
            </div>
        </div>
        """,
        unsafe_allow_html=True
    )

    st.markdown(
        '<div class="section-label">WORKSPACE</div>',
        unsafe_allow_html=True
    )

    page = st.radio(
        "Navigation",
        PAGE_OPTIONS,
        label_visibility="collapsed",
        key="bioinsight_navigation"
    )

    st.markdown("---")

    st.caption("BioInsight")
    st.caption("Version 1.0")
    st.caption("Scientific Sequence Analysis")


# ==========================================
# 6. Home Dashboard
# ==========================================

if page == "Home":

    st.markdown(
        """
        <div class="hero">
            <div class="hero-tag">BIOINFORMATICS WORKSPACE</div>
            <div class="hero-title">Welcome to BioInsight</div>
            <div class="hero-description">
                An integrated bioinformatics platform for biological
                sequence analysis, database retrieval, similarity searching,
                sequence alignment and phylogenetic analysis.
            </div>
        </div>
        """,
        unsafe_allow_html=True
    )

    # Overview metrics

    col1, col2, col3 = st.columns(3)

    with col1:
        st.metric(
            label="Analysis Modules",
            value="9"
        )

    with col2:
        st.metric(
            label="Sequence Types",
            value="DNA / RNA / Protein"
        )

    with col3:
        st.metric(
            label="Platform",
            value="Bioinformatics"
        )

    st.markdown(
        '<div class="section-label">AVAILABLE TOOLS</div>',
        unsafe_allow_html=True
    )

    st.subheader("Explore Analysis Modules")

    module_names = list(MODULES.keys())

    for row_start in range(0, len(module_names), 3):

        columns = st.columns(3)

        for column, module_name in zip(
            columns,
            module_names[row_start:row_start + 3]
        ):

            module = MODULES[module_name]

            with column:

                st.markdown(
                    f"""
                    <div class="module-card">
                        <div class="module-icon">
                            {module["icon"]}
                        </div>
                        <div class="module-title">
                            {module_name}
                        </div>
                        <div class="module-description">
                            {module["description"]}
                        </div>
                    </div>
                    """,
                    unsafe_allow_html=True
                )

    st.markdown(
        """
        <div class="home-footer">
            BioInsight Version 1.0 · Integrated Bioinformatics Analysis Platform
        </div>
        """,
        unsafe_allow_html=True
    )


# ==========================================
# 7. Analysis Module Routing
# ==========================================

elif page == "DNA Analysis":

    render_dna_analysis()


elif page == "RNA Analysis":

    render_rna_analysis()


elif page == "Protein Analysis":

    render_protein_analysis()


elif page == "FASTA Tools":

    render_fasta_tools()


elif page == "NCBI Integration":

    render_ncbi_integration()


elif page == "BLAST Analysis":

    render_blast_analysis()


elif page == "Sequence Alignment":

    render_sequence_alignment()


elif page == "Multiple Sequence Alignment":

    render_multiple_sequence_alignment()


elif page == "Phylogenetic Analysis":

    render_phylogenetic_analysis()

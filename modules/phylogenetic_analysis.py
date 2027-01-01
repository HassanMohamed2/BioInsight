
import random
import copy
import hashlib
import math

import streamlit as st
import pandas as pd
import matplotlib.pyplot as plt

from io import StringIO, BytesIO

from Bio import SeqIO, Phylo
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from Bio.Phylo.TreeConstruction import (
    DistanceMatrix,
    DistanceTreeConstructor
)


# ==========================================
# 1. Sequence Alphabets
# ==========================================

DNA_ALPHABET = set("ACGTRYSWKMBDHVN-")
PROTEIN_ALPHABET = set("ACDEFGHIKLMNPQRSTVWYBZJXUO-")

DNA_UNAMBIGUOUS = set("ACGT")
PROTEIN_UNAMBIGUOUS = set("ACDEFGHIKLMNPQRSTVWY")


# ==========================================
# 2. FASTA Validation
# ==========================================

def read_aligned_fasta(uploaded_file, sequence_type="DNA"):

    fasta_text = uploaded_file.getvalue().decode("utf-8-sig")

    if not fasta_text.strip():
        raise ValueError("FASTA file is empty.")

    records = list(SeqIO.parse(StringIO(fasta_text), "fasta"))

    if len(records) < 3:
        raise ValueError("At least three aligned sequences are required.")

    if sequence_type == "DNA":
        allowed_alphabet = DNA_ALPHABET
    elif sequence_type == "Protein":
        allowed_alphabet = PROTEIN_ALPHABET
    else:
        raise ValueError("Unsupported sequence type.")

    seen_ids = set()

    for record in records:

        record.seq = record.seq.upper()
        sequence = str(record.seq)

        if not sequence:
            raise ValueError(f"Sequence {record.id} is empty.")

        if record.id in seen_ids:
            raise ValueError(f"Duplicate sequence ID: {record.id}")

        seen_ids.add(record.id)

        invalid_characters = set(sequence) - allowed_alphabet

        if invalid_characters:
            raise ValueError(
                f"Invalid characters in {record.id}: "
                f"{', '.join(sorted(invalid_characters))}"
            )

        if set(sequence) == {"-"}:
            raise ValueError(
                f"Sequence {record.id} contains only gaps."
            )

    lengths = {len(record.seq) for record in records}

    if len(lengths) != 1:
        raise ValueError(
            "Sequences must have equal lengths. "
            "Please upload an aligned FASTA file."
        )

    if next(iter(lengths)) == 0:
        raise ValueError("Alignment is empty.")

    return records


# ==========================================
# 3. Pairwise Evolutionary Distance
# ==========================================

def calculate_pairwise_distance(
    sequence_1,
    sequence_2,
    sequence_type,
    distance_model
):

    if sequence_type == "DNA":
        valid_symbols = DNA_UNAMBIGUOUS
    elif sequence_type == "Protein":
        valid_symbols = PROTEIN_UNAMBIGUOUS
    else:
        raise ValueError("Unsupported sequence type.")

    comparable_sites = [
        (a, b)
        for a, b in zip(sequence_1, sequence_2)
        if a in valid_symbols and b in valid_symbols
    ]

    if not comparable_sites:
        raise ValueError(
            "No comparable unambiguous sites found "
            "between two sequences."
        )

    differences = sum(a != b for a, b in comparable_sites)
    p = differences / len(comparable_sites)

    if distance_model == "P-distance":
        return p

    elif distance_model == "Jukes-Cantor (JC69)":

        if sequence_type != "DNA":
            raise ValueError("JC69 is only available for DNA.")

        if p >= 0.75:
            raise ValueError("JC69 is undefined because p >= 0.75.")

        return -0.75 * math.log(1 - (4 / 3) * p)

    elif distance_model == "Poisson correction":

        if sequence_type != "Protein":
            raise ValueError(
                "Poisson correction is only available for Protein."
            )

        if p >= 1:
            raise ValueError(
                "Poisson correction is undefined because p >= 1."
            )

        return -math.log(1 - p)

    raise ValueError("Unsupported distance model.")


# ==========================================
# 4. Distance Matrix
# ==========================================

def calculate_distance_matrix(
    records,
    sequence_type="DNA",
    distance_model="P-distance"
):

    names = [record.id for record in records]
    sequences = [str(record.seq).upper() for record in records]

    matrix = []

    for i in range(len(records)):

        row = []

        for j in range(i + 1):

            if i == j:
                distance = 0.0
            else:
                distance = calculate_pairwise_distance(
                    sequences[i],
                    sequences[j],
                    sequence_type,
                    distance_model
                )

            row.append(distance)

        matrix.append(row)

    return DistanceMatrix(names, matrix)


def distance_matrix_to_dataframe(distance_matrix):

    names = distance_matrix.names

    data = [
        [
            float(distance_matrix[i, j])
            for j in range(len(names))
        ]
        for i in range(len(names))
    ]

    return pd.DataFrame(data, index=names, columns=names)


# ==========================================
# 5. Bootstrap Alignment Generation
# ==========================================

def generate_bootstrap_alignment(records, seed=None):

    if len(records) < 3:
        raise ValueError("At least three sequences are required.")

    alignment_length = len(records[0].seq)

    if alignment_length == 0:
        raise ValueError("Alignment is empty.")

    if any(
        len(record.seq) != alignment_length
        for record in records
    ):
        raise ValueError(
            "All sequences must have equal alignment lengths."
        )

    rng = random.Random(seed)

    sampled_positions = [
        rng.randrange(alignment_length)
        for _ in range(alignment_length)
    ]

    bootstrap_records = []

    for record in records:

        original_sequence = str(record.seq).upper()

        resampled_sequence = "".join(
            original_sequence[position]
            for position in sampled_positions
        )

        bootstrap_records.append(
            SeqRecord(
                Seq(resampled_sequence),
                id=record.id,
                name=record.name,
                description=record.description
            )
        )

    return bootstrap_records


# ==========================================
# 6. Build Phylogenetic Tree
# ==========================================

def build_phylogenetic_tree(
    distance_matrix,
    method="Neighbor Joining"
):

    constructor = DistanceTreeConstructor()

    if method == "Neighbor Joining":
        return constructor.nj(distance_matrix)

    elif method == "UPGMA":
        return constructor.upgma(distance_matrix)

    raise ValueError("Unsupported phylogenetic method.")


# ==========================================
# 7. Tree Splits
# ==========================================

def canonicalize_split(descendants, all_taxa, method):

    descendants = frozenset(descendants)

    if method == "Neighbor Joining":

        complement = frozenset(all_taxa - descendants)

        if (
            len(descendants) > len(complement)
            or (
                len(descendants) == len(complement)
                and tuple(sorted(descendants))
                > tuple(sorted(complement))
            )
        ):
            descendants = complement

    return descendants


def get_tree_splits(tree, method):

    splits = set()

    all_taxa = frozenset(
        terminal.name
        for terminal in tree.get_terminals()
    )

    for clade in tree.find_clades(order="postorder"):

        descendants = frozenset(
            terminal.name
            for terminal in clade.get_terminals()
        )

        if len(descendants) < 2:
            continue

        if len(descendants) >= len(all_taxa):
            continue

        splits.add(
            canonicalize_split(descendants, all_taxa, method)
        )

    return splits


# ==========================================
# 8. Bootstrap Support
# ==========================================

def calculate_bootstrap_support(
    records,
    sequence_type="DNA",
    distance_model="P-distance",
    method="Neighbor Joining",
    n_replicates=100,
    seed=None
):

    if not isinstance(n_replicates, int) or n_replicates < 1:
        raise ValueError(
            "Number of bootstrap replicates must be an integer >= 1."
        )

    original_matrix = calculate_distance_matrix(
        records,
        sequence_type,
        distance_model
    )

    original_tree = build_phylogenetic_tree(
        original_matrix,
        method
    )

    original_splits = get_tree_splits(original_tree, method)

    if not original_splits:
        return {
            "tree": original_tree,
            "support": {},
            "successful_replicates": 0,
            "failed_replicates": 0,
            "message": (
                "No non-trivial internal branches are available "
                "for bootstrap support."
            )
        }

    split_counts = {split: 0 for split in original_splits}

    successful_replicates = 0
    failed_replicates = 0

    rng = random.Random(seed)

    for _ in range(n_replicates):

        try:

            bootstrap_records = generate_bootstrap_alignment(
                records,
                seed=rng.randrange(0, 2**32)
            )

            bootstrap_matrix = calculate_distance_matrix(
                bootstrap_records,
                sequence_type,
                distance_model
            )

            bootstrap_tree = build_phylogenetic_tree(
                bootstrap_matrix,
                method
            )

            bootstrap_splits = get_tree_splits(
                bootstrap_tree,
                method
            )

            successful_replicates += 1

            for split in original_splits:
                if split in bootstrap_splits:
                    split_counts[split] += 1

        except (ValueError, ZeroDivisionError, OverflowError):
            failed_replicates += 1

    if successful_replicates == 0:
        raise ValueError(
            "All bootstrap replicates failed. "
            "Check your alignment and distance model."
        )

    support = {
        split: (count / successful_replicates) * 100
        for split, count in split_counts.items()
    }

    all_taxa = frozenset(record.id for record in records)

    for clade in original_tree.find_clades(order="postorder"):

        if clade.is_terminal():
            continue

        descendants = frozenset(
            terminal.name
            for terminal in clade.get_terminals()
        )

        if len(descendants) >= len(all_taxa):
            continue

        split = canonicalize_split(
            descendants,
            all_taxa,
            method
        )

        if split in support:
            clade.confidence = round(support[split], 2)

    return {
        "tree": original_tree,
        "support": support,
        "successful_replicates": successful_replicates,
        "failed_replicates": failed_replicates,
        "message": None
    }


# ==========================================
# 9. Newick Export
# ==========================================

def export_tree_newick(tree, include_support=False):

    tree_to_export = copy.deepcopy(tree)

    if include_support:

        for clade in tree_to_export.find_clades():

            if (
                not clade.is_terminal()
                and clade.confidence is not None
            ):
                clade.name = str(clade.confidence)
                clade.confidence = None

    output = StringIO()

    Phylo.write(tree_to_export, output, "newick")

    return output.getvalue()


# ==========================================
# 10. Tree Plotting and Export
# ==========================================

def draw_phylogenetic_tree(tree, layout="Rectangular"):

    if layout == "Circular":
        return draw_circular_phylogenetic_tree(tree)

    figure, axis = plt.subplots(figsize=(12, 7))

    Phylo.draw(
        tree,
        axes=axis,
        do_show=False,
        show_confidence=True
    )

    axis.set_title("Phylogenetic Tree", fontsize=14)
    figure.tight_layout()

    return figure


def draw_circular_phylogenetic_tree(tree):

    terminals = tree.get_terminals()

    if len(terminals) < 2:
        raise ValueError(
            "At least two terminal sequences are required."
        )

    figure, axis = plt.subplots(figsize=(12, 12))

    number_of_terminals = len(terminals)

    # --------------------------------------
    # Assign terminal angles
    # --------------------------------------

    terminal_angles = {
        terminal: (2 * math.pi * index / number_of_terminals)
        for index, terminal in enumerate(terminals)
    }

    # --------------------------------------
    # Calculate internal node angles
    # --------------------------------------

    angles = {}

    for clade in tree.find_clades(order="postorder"):

        if clade.is_terminal():

            angles[clade] = terminal_angles[clade]

        else:

            descendants = clade.get_terminals()

            descendant_indices = [
                terminals.index(terminal)
                for terminal in descendants
            ]

            first_angle = min(descendant_indices) * (
                2 * math.pi / number_of_terminals
            )

            last_angle = max(descendant_indices) * (
                2 * math.pi / number_of_terminals
            )

            angles[clade] = (
                first_angle + last_angle
            ) / 2

    # --------------------------------------
    # Calculate radial branch positions
    # --------------------------------------

    radii = {}

    def calculate_radius(clade, parent_radius=0.0):

        branch_length = clade.branch_length

        if branch_length is None:
            branch_length = 0.0

        # Negative branch lengths are clipped only for display.
        radius = parent_radius + max(
            0.0,
            float(branch_length)
        )

        radii[clade] = radius

        for child in clade.clades:
            calculate_radius(child, radius)

    calculate_radius(tree.root)

    max_radius = max(radii.values())

    if max_radius <= 0:
        max_radius = 1.0

    # --------------------------------------
    # Draw radial branches
    # --------------------------------------

    for parent in tree.find_clades():

        parent_angle = angles[parent]
        parent_radius = radii[parent]

        for child in parent.clades:

            child_angle = angles[child]
            child_radius = radii[child]

            # Draw radial branch
            radial_x = [
                parent_radius * math.cos(child_angle),
                child_radius * math.cos(child_angle)
            ]

            radial_y = [
                parent_radius * math.sin(child_angle),
                child_radius * math.sin(child_angle)
            ]

            axis.plot(
                radial_x,
                radial_y,
                color="black",
                linewidth=1.2
            )

            # Draw circular connection at parent radius
            if parent_radius > 0:

                angle_difference = child_angle - parent_angle

                arc_angles = [
                    parent_angle
                    + angle_difference * step / 30
                    for step in range(31)
                ]

                arc_x = [
                    parent_radius * math.cos(angle)
                    for angle in arc_angles
                ]

                arc_y = [
                    parent_radius * math.sin(angle)
                    for angle in arc_angles
                ]

                axis.plot(
                    arc_x,
                    arc_y,
                    color="black",
                    linewidth=1.2
                )

    # --------------------------------------
    # Draw Bootstrap Support
    # --------------------------------------

    for clade in tree.find_clades():

        if clade.is_terminal():
            continue

        if clade.confidence is None:
            continue

        angle = angles[clade]
        radius = radii[clade]

        x = radius * math.cos(angle)
        y = radius * math.sin(angle)

        axis.text(
            x,
            y,
            f"{clade.confidence:.0f}%",
            fontsize=8,
            color="red",
            ha="center",
            va="center",
            bbox={
                "facecolor": "white",
                "edgecolor": "none",
                "alpha": 0.85
            }
        )

    # --------------------------------------
    # Draw Sequence Labels
    # --------------------------------------

    label_radius = max_radius * 1.08

    for terminal in terminals:

        angle = angles[terminal]

        x = label_radius * math.cos(angle)
        y = label_radius * math.sin(angle)

        horizontal_alignment = (
            "left" if math.cos(angle) >= 0 else "right"
        )

        axis.text(
            x,
            y,
            terminal.name,
            fontsize=9,
            ha=horizontal_alignment,
            va="center"
        )

    axis.set_title(
        "Circular Phylogenetic Tree",
        fontsize=15,
        pad=20
    )

    axis.set_aspect("equal")
    axis.axis("off")

    figure.tight_layout()

    return figure


def export_tree_figure(figure, image_format="png"):

    if image_format not in {"png", "pdf"}:
        raise ValueError("Image format must be 'png' or 'pdf'.")

    output = BytesIO()

    figure.savefig(
        output,
        format=image_format,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    output.seek(0)

    return output.getvalue()


# ==========================================
# 11. Advanced Tree Statistics
# ==========================================

def calculate_patristic_distances(tree):

    terminals = tree.get_terminals()
    rows = []

    for i in range(len(terminals)):

        for j in range(i + 1, len(terminals)):

            name_1 = terminals[i].name
            name_2 = terminals[j].name

            distance = float(
                tree.distance(name_1, name_2)
            )

            rows.append({
                "Sequence 1": name_1,
                "Sequence 2": name_2,
                "Patristic Distance": distance
            })

    return pd.DataFrame(rows)


def get_internal_clades(tree):

    clades = []

    for clade in tree.find_clades(order="postorder"):

        if clade.is_terminal():
            continue

        taxa = sorted(
            terminal.name
            for terminal in clade.get_terminals()
        )

        if len(taxa) < 2:
            continue

        if len(taxa) == len(tree.get_terminals()):
            continue

        clades.append({
            "Clade": " + ".join(taxa),
            "Number of Sequences": len(taxa),
            "Taxa": taxa,
            "Branch Length": (
                float(clade.branch_length)
                if clade.branch_length is not None
                else None
            ),
            "Bootstrap Support": clade.confidence
        })

    return clades


def calculate_clade_distance_statistics(tree):

    clades = get_internal_clades(tree)
    rows = []

    for clade in clades:

        taxa = clade["Taxa"]
        distances = []

        for i in range(len(taxa)):

            for j in range(i + 1, len(taxa)):

                distances.append(
                    float(tree.distance(taxa[i], taxa[j]))
                )

        if distances:

            rows.append({
                "Clade": clade["Clade"],
                "Sequences": clade["Number of Sequences"],
                "Mean Within-Clade Distance": sum(distances) / len(distances),
                "Minimum Within-Clade Distance": min(distances),
                "Maximum Within-Clade Distance": max(distances)
            })

    return pd.DataFrame(rows)


def calculate_intercluster_distances(clusters, tree):

    rows = []
    cluster_items = list(clusters.items())

    for i in range(len(cluster_items)):

        name_1, taxa_1 = cluster_items[i]

        for j in range(i + 1, len(cluster_items)):

            name_2, taxa_2 = cluster_items[j]

            distances = []

            for taxon_1 in taxa_1:
                for taxon_2 in taxa_2:

                    distances.append(
                        float(tree.distance(taxon_1, taxon_2))
                    )

            if distances:

                rows.append({
                    "Cluster 1": name_1,
                    "Cluster 2": name_2,
                    "Minimum Distance": min(distances),
                    "Mean Distance": sum(distances) / len(distances),
                    "Maximum Distance": max(distances)
                })

    return pd.DataFrame(rows)


def assign_distance_clusters(tree, threshold):

    terminals = [
        terminal.name
        for terminal in tree.get_terminals()
    ]

    parent = {name: name for name in terminals}

    def find(name):

        while parent[name] != name:
            parent[name] = parent[parent[name]]
            name = parent[name]

        return name

    def union(name_1, name_2):

        root_1 = find(name_1)
        root_2 = find(name_2)

        if root_1 != root_2:
            parent[root_2] = root_1

    for i in range(len(terminals)):

        for j in range(i + 1, len(terminals)):

            distance = float(
                tree.distance(terminals[i], terminals[j])
            )

            if distance <= threshold:
                union(terminals[i], terminals[j])

    groups = {}

    for name in terminals:

        root = find(name)
        groups.setdefault(root, []).append(name)

    ordered_groups = sorted(
        groups.values(),
        key=lambda group: min(group)
    )

    clusters = {
        f"Cluster {index + 1}": sorted(group)
        for index, group in enumerate(ordered_groups)
    }

    return clusters


def interpret_bootstrap_support(value):

    if value is None:
        return "Not available"

    if value >= 90:
        return "High support"

    elif value >= 70:
        return "Moderate support"

    elif value >= 50:
        return "Low support"

    return "Very low support"


def build_scientific_warnings(
    method,
    sequence_type,
    distance_model,
    has_bootstrap
):

    warnings = [
        (
            "A phylogenetic tree is a model-based estimate. "
            "It should not be treated as a proven evolutionary history."
        ),
        (
            "Patristic distance is the sum of branch lengths along "
            "the path connecting two tips."
        ),
        (
            "Cluster assignments depend on the selected distance "
            "threshold and are not equivalent to species identification."
        ),
        (
            "Ambiguous characters and gaps are excluded from pairwise "
            "distance calculations. Different sequence pairs may therefore "
            "have different numbers of comparable sites."
        )
    ]

    if method == "Neighbor Joining":
        warnings.append(
            "Neighbor Joining produces an unrooted tree. Its displayed "
            "root is a representation and does not establish an ancestor."
        )

        warnings.append(
            "Neighbor Joining can produce negative branch lengths "
            "because of sampling variation or model limitations."
        )

    if method == "UPGMA":
        warnings.append(
            "UPGMA assumes an approximately constant evolutionary rate "
            "among lineages (molecular-clock assumption)."
        )

    if distance_model == "P-distance":
        warnings.append(
            "P-distance does not correct for multiple substitutions "
            "at the same site and may underestimate evolutionary distance."
        )

    if distance_model == "Jukes-Cantor (JC69)":
        warnings.append(
            "JC69 assumes equal nucleotide frequencies and equal "
            "substitution rates among nucleotide types."
        )

    if distance_model == "Poisson correction":
        warnings.append(
            "Poisson correction is a simple protein distance model "
            "and does not account for amino-acid-specific substitution rates."
        )

    if sequence_type == "Protein":
        warnings.append(
            "Protein distance calculations use only the 20 canonical "
            "amino acids. Ambiguous or rare symbols are excluded."
        )

    if has_bootstrap:
        warnings.append(
            "Bootstrap support measures how frequently a split is recovered "
            "under alignment-column resampling and the selected analysis "
            "settings. It is not the probability that a clade is true."
        )

    return warnings


# ==========================================
# 12. Main Interface
# ==========================================

def render_phylogenetic_analysis():

    st.title("Phylogenetic Tree Analysis")

    st.write(
        "Build evolutionary trees from aligned DNA or Protein sequences."
    )

    st.info(
        "Upload an aligned FASTA file generated by a "
        "Multiple Sequence Alignment tool such as MAFFT."
    )

    st.divider()

    # --------------------------------------
    # 1. Sequence Type
    # --------------------------------------

    st.subheader("1. Sequence Type")

    sequence_type = st.selectbox(
        "Select sequence type:",
        ["DNA", "Protein"],
        key="phylo_sequence_type"
    )

    # --------------------------------------
    # 2. Distance Model
    # --------------------------------------

    st.subheader("2. Evolutionary Distance Model")

    if sequence_type == "DNA":
        available_models = [
            "P-distance",
            "Jukes-Cantor (JC69)"
        ]
    else:
        available_models = [
            "P-distance",
            "Poisson correction"
        ]

    distance_model = st.selectbox(
        "Select distance model:",
        available_models,
        key="phylo_distance_model"
    )

    model_descriptions = {
        "P-distance":
            "Proportion of different comparable aligned sites.",
        "Jukes-Cantor (JC69)":
            "Corrects DNA p-distance under equal base frequencies "
            "and equal substitution rates.",
        "Poisson correction":
            "Corrects protein p-distance under a simple "
            "equal-rate Poisson substitution model."
    }

    st.caption(model_descriptions[distance_model])

    st.divider()

    # --------------------------------------
    # 3. FASTA Upload
    # --------------------------------------

    st.subheader("3. Upload Aligned FASTA")

    uploaded_file = st.file_uploader(
        "Upload aligned FASTA file",
        type=["fasta", "fa", "fas", "fna"],
        key="phylo_fasta_upload"
    )

    if uploaded_file is None:

        st.info("Please upload an aligned FASTA file.")

        for key in [
            "phylo_result",
            "phylo_bootstrap_result",
            "phylo_analysis_hash"
        ]:
            st.session_state.pop(key, None)

        return

    try:

        file_hash = hashlib.sha256(
            uploaded_file.getvalue()
        ).hexdigest()

        analysis_hash = hashlib.sha256(
            (
                file_hash
                + sequence_type
                + distance_model
            ).encode()
        ).hexdigest()

        previous_hash = st.session_state.get(
            "phylo_analysis_hash"
        )

        if previous_hash != analysis_hash:

            st.session_state.pop("phylo_result", None)
            st.session_state.pop("phylo_bootstrap_result", None)

            st.session_state["phylo_analysis_hash"] = analysis_hash

        records = read_aligned_fasta(
            uploaded_file,
            sequence_type
        )

        st.success(
            f"{len(records)} aligned sequences loaded successfully."
        )

        st.write(f"Sequence Type: {sequence_type}")
        st.write(f"Alignment Length: {len(records[0].seq)}")

        preview = pd.DataFrame([
            {
                "Sequence ID": record.id,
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

        # --------------------------------------
        # 4. Evolutionary Distance Matrix
        # --------------------------------------

        st.subheader("4. Evolutionary Distance Matrix")

        distance_matrix = calculate_distance_matrix(
            records,
            sequence_type,
            distance_model
        )

        distance_df = distance_matrix_to_dataframe(
            distance_matrix
        )

        st.write(f"Distance model: {distance_model}")

        st.dataframe(
            distance_df,
            use_container_width=True
        )

        st.download_button(
            "Download Distance Matrix CSV",
            data=distance_df.to_csv().encode("utf-8"),
            file_name="evolutionary_distance_matrix.csv",
            mime="text/csv"
        )

        st.divider()

        # --------------------------------------
        # 5. Tree Construction
        # --------------------------------------

        st.subheader("5. Tree Construction")

        method = st.selectbox(
            "Select tree construction method:",
            ["Neighbor Joining", "UPGMA"],
            key="phylo_method"
        )

        stored_result = st.session_state.get("phylo_result")

        if (
            stored_result is not None
            and stored_result["method"] != method
        ):
            st.session_state.pop("phylo_result", None)
            st.session_state.pop("phylo_bootstrap_result", None)

        if st.button(
            "Build Phylogenetic Tree",
            type="primary",
            use_container_width=True
        ):

            tree = build_phylogenetic_tree(
                distance_matrix,
                method
            )

            st.session_state["phylo_result"] = {
                "tree": tree,
                "method": method,
                "analysis_hash": analysis_hash,
                "sequence_type": sequence_type,
                "distance_model": distance_model
            }

            st.session_state.pop(
                "phylo_bootstrap_result",
                None
            )

        result = st.session_state.get("phylo_result")

        if result is None:
            return

        if result["analysis_hash"] != analysis_hash:
            return

        if result["method"] != method:
            return

        st.divider()

        # --------------------------------------
        # 6. Original Tree Results
        # --------------------------------------

        st.header("6. Phylogenetic Tree Results")

        st.write(f'Method: {result["method"]}')
        st.write(f'Model: {result["distance_model"]}')

        tree_layout = st.selectbox(
            "Select Tree Visualization:",
            ["Rectangular", "Circular"],
            key="phylo_tree_layout"
        )

        figure = draw_phylogenetic_tree(
            result["tree"],
            layout=tree_layout
        )

        st.pyplot(figure)

        png_data = export_tree_figure(figure, "png")
        pdf_data = export_tree_figure(figure, "pdf")

        col1, col2 = st.columns(2)

        with col1:
            st.download_button(
                "Download Tree as PNG",
                data=png_data,
                file_name="phylogenetic_tree.png",
                mime="image/png",
                key="download_original_tree_png"
            )

        with col2:
            st.download_button(
                "Download Tree as PDF",
                data=pdf_data,
                file_name="phylogenetic_tree.pdf",
                mime="application/pdf",
                key="download_original_tree_pdf"
            )

        plt.close(figure)

        # --------------------------------------
        # 7. Original Newick
        # --------------------------------------

        st.subheader("7. Newick Format")

        newick_text = export_tree_newick(result["tree"])

        st.code(newick_text, language="text")

        st.download_button(
            "Download Newick Tree",
            data=newick_text,
            file_name="phylogenetic_tree.nwk",
            mime="text/plain"
        )

        st.divider()

        # --------------------------------------
        # 8. Bootstrap Analysis
        # --------------------------------------

        st.header("8. Bootstrap Analysis")

        st.write(
            "Evaluate the stability of internal tree branches "
            "using alignment-column resampling."
        )

        st.caption(
            "Each replicate samples alignment columns with replacement."
        )

        n_replicates = st.selectbox(
            "Number of Bootstrap Replicates:",
            [100, 500, 1000],
            index=0,
            key="phylo_bootstrap_replicates"
        )

        bootstrap_seed = st.number_input(
            "Random Seed:",
            min_value=0,
            max_value=2147483647,
            value=42,
            step=1,
            key="phylo_bootstrap_seed"
        )

        if st.button(
            "Run Bootstrap Analysis",
            type="primary",
            use_container_width=True
        ):

            with st.spinner(
                f"Running {n_replicates} Bootstrap replicates..."
            ):

                bootstrap_result = calculate_bootstrap_support(
                    records=records,
                    sequence_type=sequence_type,
                    distance_model=distance_model,
                    method=method,
                    n_replicates=int(n_replicates),
                    seed=int(bootstrap_seed)
                )

                st.session_state["phylo_bootstrap_result"] = {
                    **bootstrap_result,
                    "analysis_hash": analysis_hash,
                    "method": method,
                    "n_replicates": int(n_replicates),
                    "seed": int(bootstrap_seed)
                }

        bootstrap_result = st.session_state.get(
            "phylo_bootstrap_result"
        )

        if bootstrap_result is None:

            st.info(
                "Run Bootstrap Analysis to calculate branch support."
            )

            return

        if (
            bootstrap_result["analysis_hash"] != analysis_hash
            or bootstrap_result["method"] != method
        ):
            return

        if (
            bootstrap_result["n_replicates"] != int(n_replicates)
            or bootstrap_result["seed"] != int(bootstrap_seed)
        ):

            st.info(
                "Bootstrap settings have changed. "
                "Run Bootstrap Analysis again to update the results."
            )

            return

        st.divider()

        # --------------------------------------
        # 9. Bootstrap Results
        # --------------------------------------

        st.subheader("9. Bootstrap Results")

        successful = bootstrap_result["successful_replicates"]
        failed = bootstrap_result["failed_replicates"]

        col1, col2, col3 = st.columns(3)

        col1.metric(
            "Requested Replicates",
            bootstrap_result["n_replicates"]
        )

        col2.metric("Successful", successful)
        col3.metric("Failed", failed)

        if bootstrap_result["message"]:

            st.info(bootstrap_result["message"])

        else:

            if failed > 0:
                st.warning(
                    f"{failed} replicates failed and were excluded "
                    "from the support denominator."
                )

            support_rows = []

            for split, value in bootstrap_result["support"].items():

                support_rows.append({
                    "Taxa Group": " + ".join(sorted(split)),
                    "Bootstrap Support (%)": round(value, 2),
                    "Interpretation": interpret_bootstrap_support(value)
                })

            support_df = pd.DataFrame(support_rows)

            st.subheader("Branch Support Values")

            st.dataframe(
                support_df,
                use_container_width=True,
                hide_index=True
            )

            # Bootstrap tree

            st.subheader("Phylogenetic Tree with Bootstrap Support")

            st.caption(
                "Percentages displayed beside internal branches "
                "represent Bootstrap Support."
            )

            bootstrap_tree = bootstrap_result["tree"]

            figure = draw_phylogenetic_tree(
                bootstrap_tree,
                layout=tree_layout
            )

            st.pyplot(figure)

            bootstrap_png = export_tree_figure(figure, "png")
            bootstrap_pdf = export_tree_figure(figure, "pdf")

            col1, col2 = st.columns(2)

            with col1:
                st.download_button(
                    "Download Bootstrap Tree as PNG",
                    data=bootstrap_png,
                    file_name="bootstrap_phylogenetic_tree.png",
                    mime="image/png",
                    key="download_bootstrap_tree_png"
                )

            with col2:
                st.download_button(
                    "Download Bootstrap Tree as PDF",
                    data=bootstrap_pdf,
                    file_name="bootstrap_phylogenetic_tree.pdf",
                    mime="application/pdf",
                    key="download_bootstrap_tree_pdf"
                )

            plt.close(figure)

            st.subheader("Bootstrap Newick Tree")

            bootstrap_newick = export_tree_newick(
                bootstrap_tree,
                include_support=True
            )

            st.code(bootstrap_newick, language="text")

            st.download_button(
                "Download Bootstrap Newick Tree",
                data=bootstrap_newick,
                file_name="bootstrap_phylogenetic_tree.nwk",
                mime="text/plain"
            )

        st.divider()

        # --------------------------------------
        # 10. Advanced Tree Interpretation
        # --------------------------------------

        st.header(
            "10. Phylogenetic Tree Interpretation & Advanced Statistics"
        )

        st.write(
            "Explore patristic distances, internal clades, "
            "cluster assignments and scientific interpretation."
        )

        tree = bootstrap_result["tree"]

        # --------------------------------------
        # 10.1 Closest Sequence Pairs
        # --------------------------------------

        st.subheader("10.1 Closest Sequence Pairs")

        patristic_df = calculate_patristic_distances(tree)

        if patristic_df.empty:

            st.info(
                "Not enough terminal sequences to calculate pairwise distances."
            )

        else:

            patristic_df = patristic_df.sort_values(
                "Patristic Distance",
                ascending=True
            ).reset_index(drop=True)

            st.caption(
                "Patristic distance is the sum of branch lengths "
                "connecting two terminal sequences."
            )

            st.dataframe(
                patristic_df,
                use_container_width=True,
                hide_index=True
            )

            closest_pair = patristic_df.iloc[0]

            st.success(
                f"Closest pair: {closest_pair['Sequence 1']} and "
                f"{closest_pair['Sequence 2']} "
                f"(distance = {closest_pair['Patristic Distance']:.6f})"
            )

            st.download_button(
                "Download Patristic Distances CSV",
                data=patristic_df.to_csv(index=False).encode("utf-8"),
                file_name="patristic_distances.csv",
                mime="text/csv"
            )

        # --------------------------------------
        # 10.2 Internal Clades
        # --------------------------------------

        st.subheader("10.2 Internal Clades")

        clades = get_internal_clades(tree)

        if not clades:

            st.info(
                "No non-trivial internal clades were found."
            )

        else:

            clade_rows = []

            for clade in clades:

                support_value = clade["Bootstrap Support"]

                clade_rows.append({
                    "Clade": clade["Clade"],
                    "Number of Sequences": clade["Number of Sequences"],
                    "Branch Length": clade["Branch Length"],
                    "Bootstrap Support (%)": support_value,
                    "Support Interpretation": interpret_bootstrap_support(
                        support_value
                    )
                })

            clade_df = pd.DataFrame(clade_rows)

            st.dataframe(
                clade_df,
                use_container_width=True,
                hide_index=True
            )

            st.download_button(
                "Download Internal Clades CSV",
                data=clade_df.to_csv(index=False).encode("utf-8"),
                file_name="internal_clades.csv",
                mime="text/csv"
            )

        # --------------------------------------
        # 10.3 Within-Clade Distances
        # --------------------------------------

        st.subheader("10.3 Within-Clade Distance Statistics")

        within_df = calculate_clade_distance_statistics(tree)

        if within_df.empty:

            st.info(
                "No internal clades with at least two terminal sequences "
                "were available for this calculation."
            )

        else:

            st.dataframe(
                within_df,
                use_container_width=True,
                hide_index=True
            )

            st.download_button(
                "Download Within-Clade Statistics CSV",
                data=within_df.to_csv(index=False).encode("utf-8"),
                file_name="within_clade_statistics.csv",
                mime="text/csv"
            )

        # --------------------------------------
        # 10.4 Distance-Based Clustering
        # --------------------------------------

        st.subheader("10.4 Distance-Based Clustering")

        st.warning(
            "Clusters in this section are operational groups based on "
            "a user-selected patristic-distance threshold. They are not "
            "automatically biological species or confirmed evolutionary taxa."
        )

        if patristic_df.empty:

            st.info(
                "Clustering requires at least two terminal sequences."
            )

        else:

            max_distance = float(
                patristic_df["Patristic Distance"].max()
            )

            default_threshold = float(
                patristic_df["Patristic Distance"].median()
            )

            if max_distance > 0:

                threshold = st.number_input(
                    "Patristic Distance Threshold:",
                    min_value=0.0,
                    max_value=max_distance,
                    value=min(default_threshold, max_distance),
                    step=max(max_distance / 100, 0.000001),
                    format="%.6f",
                    key="phylo_cluster_threshold"
                )

            else:

                threshold = 0.0

                st.info(
                    "All patristic distances are zero. "
                    "The clustering threshold is fixed at zero."
                )

            clusters = assign_distance_clusters(
                tree,
                threshold
            )

            st.metric(
                "Number of Operational Clusters",
                len(clusters)
            )

            cluster_rows = []

            for cluster_name, taxa in clusters.items():

                cluster_rows.append({
                    "Cluster": cluster_name,
                    "Number of Sequences": len(taxa),
                    "Sequences": ", ".join(taxa)
                })

            cluster_df = pd.DataFrame(cluster_rows)

            st.dataframe(
                cluster_df,
                use_container_width=True,
                hide_index=True
            )

            st.download_button(
                "Download Cluster Assignments CSV",
                data=cluster_df.to_csv(index=False).encode("utf-8"),
                file_name="phylogenetic_clusters.csv",
                mime="text/csv"
            )

            # Inter-cluster distances

            st.subheader("10.5 Inter-Cluster Distances")

            intercluster_df = calculate_intercluster_distances(
                clusters,
                tree
            )

            if intercluster_df.empty:

                st.info(
                    "At least two clusters are required to calculate "
                    "inter-cluster distances."
                )

            else:

                st.dataframe(
                    intercluster_df,
                    use_container_width=True,
                    hide_index=True
                )

                st.download_button(
                    "Download Inter-Cluster Distances CSV",
                    data=intercluster_df.to_csv(index=False).encode("utf-8"),
                    file_name="intercluster_distances.csv",
                    mime="text/csv"
                )

        # --------------------------------------
        # 10.6 Bootstrap Interpretation
        # --------------------------------------

        st.subheader("10.6 Bootstrap Support Interpretation")

        if bootstrap_result["support"]:

            support_values = list(
                bootstrap_result["support"].values()
            )

            average_support = sum(support_values) / len(support_values)

            high_support_count = sum(
                value >= 90 for value in support_values
            )

            moderate_support_count = sum(
                70 <= value < 90 for value in support_values
            )

            low_support_count = sum(
                value < 70 for value in support_values
            )

            col1, col2, col3 = st.columns(3)

            col1.metric(
                "Mean Branch Support",
                f"{average_support:.2f}%"
            )

            col2.metric(
                "Branches >= 90%",
                high_support_count
            )

            col3.metric(
                "Branches < 70%",
                low_support_count
            )

            st.write(
                f"Branches with support from 70% to below 90%: "
                f"{moderate_support_count}"
            )

            st.caption(
                "These categories are descriptive heuristics, not universal "
                "statistical cutoffs. Bootstrap support is conditional on "
                "the alignment, evolutionary distance model and tree method."
            )

        else:

            st.info(
                "Bootstrap interpretation is unavailable because "
                "no non-trivial internal branches were evaluated."
            )

        # --------------------------------------
        # 10.7 Scientific Warnings
        # --------------------------------------

        st.subheader("10.7 Scientific Warnings & Limitations")

        warnings = build_scientific_warnings(
            method=method,
            sequence_type=sequence_type,
            distance_model=distance_model,
            has_bootstrap=bool(bootstrap_result["support"])
        )

        for warning in warnings:
            st.warning(warning)

    except Exception as error:

        st.error(
            f"Phylogenetic Analysis Error: {error}"
        )

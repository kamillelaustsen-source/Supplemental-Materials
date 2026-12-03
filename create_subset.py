
import pandas as pd
from ete3 import Tree
from pathlib import Path


# ==========================================
# 1. LOAD FILES
# ==========================================

print("\nRUNNING NEW SHORT-LABEL VERSION")

folder = Path(__file__).resolve().parent

print(f"Working folder: {folder}")

# Load the Excel file containing the candidates

candidates = pd.read_excel(
    folder / "20_BL_candidate_list_FINAL.xlsx",
    sheet_name="Candidate overview"
)

# Load GTDB bacterial taxonomy

taxonomy = pd.read_csv(
    folder / "bac120_taxonomy.tsv",
    sep="\t",
    header=None,
    names=["Genome_ID", "Taxonomy"]
)

# Separate taxonomy into individual ranks

ranks = [
    "Domain",
    "Phylum",
    "Class",
    "Order",
    "Family",
    "Genus",
    "Species"
]

taxonomy[ranks] = taxonomy["Taxonomy"].str.split(
    ";", expand=True
)

# Remove GTDB prefixes

for rank in ranks:
    taxonomy[rank] = taxonomy[rank].str[3:].str.strip()

print("Taxonomy loaded successfully.")
print(f"Number of candidates: {len(candidates)}")


# ==========================================
# 2. LOAD THE GTDB PHYLOGENETIC TREE
# ==========================================

print("\nLoading the GTDB phylogenetic tree...")

tree = Tree(
    str(folder / "bac120.tree"),
    format=1,
    quoted_node_names=True
)

# Get genome IDs present in the tree

tree_ids = set(tree.get_leaf_names())

# Only retain genomes present in the tree

taxonomy = taxonomy[
    taxonomy["Genome_ID"].isin(tree_ids)
].copy()

# Sort genome IDs for reproducible selection

taxonomy = taxonomy.sort_values("Genome_ID")

print("Phylogenetic tree loaded successfully.")
print(f"Available genomes: {len(taxonomy)}")

if taxonomy.empty:
    raise ValueError(
        "No matching genome IDs between the tree "
        "and taxonomy file. Check GTDB releases."
    )


# ==========================================
# 3. DEFINE THE FIVE REFERENCE GENERA
# ==========================================

references = [
    "Bacillus",
    "Vibrio",
    "Escherichia",
    "Pseudomonas",
    "Streptomyces"
]

# Dictionary for selected genomes

selected = {}

# List for recording taxonomy matches

records = []

# Taxonomic hierarchy from most specific
# to least specific

search_ranks = [
    "Species",
    "Genus",
    "Family",
    "Order",
    "Class",
    "Phylum"
]


# ==========================================
# 4. FUNCTION TO CLEAN TAXONOMIC NAMES
# ==========================================

def clean_taxon(taxon):

    if pd.isna(taxon):
        return None

    taxon = str(taxon).strip()

    # Remove GTDB prefixes if present

    prefixes = [
        "d__", "p__", "c__", "o__",
        "f__", "g__", "s__"
    ]

    if taxon[:3] in prefixes:
        taxon = taxon[3:].strip()

    # Skip missing or unclassified taxonomy

    if taxon.lower() in [
        "",
        "unclassified",
        "unknown",
        "nan",
        "na",
        "none",
        "unassigned",
        "n/a"
    ]:
        return None

    return taxon


# ==========================================
# 5. FUNCTION TO FIND MATCHING GENOMES
# ==========================================

def find_genome(label, classification, group):

    # References are searched ONLY at genus level

    if group == "Reference":

        ranks_to_search = ["Genus"]

    # Candidates are searched through
    # the complete taxonomic hierarchy

    else:

        ranks_to_search = search_ranks

    matches = taxonomy.iloc[0:0]
    match_level = "Unmatched"
    matched_taxon = None

    for rank in ranks_to_search:

        taxon = clean_taxon(
            classification.get(rank)
        )

        if taxon is None:
            continue

        # Search GTDB at the current rank

        matches = taxonomy[
            taxonomy[rank] == taxon
        ]

        # Stop searching if a match is found

        if not matches.empty:

            match_level = rank
            matched_taxon = taxon
            break

        print(
            f"  {label}: No {rank} match "
            f"for {taxon}."
        )

    # Record unsuccessful matches

    if matches.empty:

        print(f"NOT FOUND: {label}")

        records.append({
            "Label": label,
            "Group": group,
            "Match_level": "Unmatched",
            "Matched_taxon": None,
            "Available_matches": 0,
            "Genome_ID": None,
            "GTDB_species": None,
            "GTDB_taxonomy": None,
            **classification
        })

        return

    # Select one representative genome

    genome = matches.iloc[0]
    genome_id = genome["Genome_ID"]

    # Combine labels if multiple candidates
    # share the same representative genome

    selected.setdefault(
        genome_id, []
    ).append(label)

    # Record matching information

    records.append({
        "Label": label,
        "Group": group,
        "Match_level": match_level,
        "Matched_taxon": matched_taxon,
        "Available_matches": len(matches),
        "Genome_ID": genome_id,
        "GTDB_species": genome["Species"],
        "GTDB_taxonomy": genome["Taxonomy"],
        **classification
    })

    print(
        f"{label} -> {matched_taxon} "
        f"({match_level} match)"
    )

    print(
        f"  Representative: {genome['Species']}"
    )

    print(
        f"  Genome ID: {genome_id}"
    )


# ==========================================
# 6. FIND THE FIVE REFERENCE GENERA
# ==========================================

print("\n--- REFERENCE GENERA ---")

for genus in references:

    classification = {
        "Genus": genus
    }

    label = "REF_" + genus

    find_genome(
        label,
        classification,
        "Reference"
    )


# ==========================================
# 7. FIND THE 20 CANDIDATES
# ==========================================

print("\n--- CANDIDATE ORGANISMS ---")

for _, row in candidates.iterrows():

    candidate_id = int(
        row["FASTA candidate #"]
    )

    classification = {
        "Species": row["Species"],
        "Genus": row["Genus"],
        "Family": row["Family"],
        "Order": row["Order"],
        "Class": row["Class"],
        "Phylum": row["Phylum"]
    }

    label = f"Candidate_{candidate_id}"

    find_genome(
        label,
        classification,
        "Candidate"
    )


# ==========================================
# 8. CHECK TAXONOMIC MATCHES
# ==========================================

results = pd.DataFrame(records)

reference_results = results[
    results["Group"] == "Reference"
]

missing_references = reference_results[
    reference_results["Match_level"] == "Unmatched"
]

if not missing_references.empty:

    print("\nWARNING: Missing reference genera:")

    print(
        missing_references["Label"].to_string(
            index=False
        )
    )

else:

    print(
        "\nAll five reference genera "
        "found successfully."
    )


# ==========================================
# 9. PRUNE THE GTDB PHYLOGENETIC TREE
# ==========================================

print("\nPruning the GTDB phylogenetic tree...")

if len(selected) < 2:

    raise ValueError(
        "Too few matching genomes to create a tree."
    )

tree.prune(
    list(selected.keys()),
    preserve_branch_length=True
)


# ==========================================
# 10. CREATE SHORT TREE LABELS
# ==========================================

# Candidate labels:
# Candidate 1
# Candidate 2
# Candidate 3
#
# Shared representative:
# Candidates 7 & 13
#
# Reference labels:
# REF Bacillus
# REF Vibrio
# REF Escherichia
# REF Pseudomonas
# REF Streptomyces
#
# No species names or taxonomic ranks
# are included in the tree labels.

genome_to_tip = {}

for leaf in tree.iter_leaves():

    genome_id = leaf.name
    labels = selected[genome_id]

    candidate_numbers = []
    reference_labels = []

    for label in labels:

        if label.startswith("Candidate_"):

            number = int(label.split("_")[1])
            candidate_numbers.append(number)

        elif label.startswith("REF_"):

            reference_labels.append(label)

    tip_labels = []

    # Keep short reference genus names

    tip_labels.extend(reference_labels)

    # Sort candidate numbers

    candidate_numbers.sort()

    # Single candidate

    if len(candidate_numbers) == 1:

        tip_labels.append(
            f"Candidate_{candidate_numbers[0]}"
        )

    # Multiple candidates sharing one genome

    elif len(candidate_numbers) > 1:

        numbers = "_&_".join(
            str(number)
            for number in candidate_numbers
        )

        tip_labels.append(
            f"Candidates_{numbers}"
        )

    # Combine labels if a candidate and reference
    # share the same representative genome

    leaf.name = "__".join(tip_labels)

    genome_to_tip[genome_id] = leaf.name


# Add final tree labels to the matching records

results["Tree_tip"] = results["Genome_ID"].map(
    genome_to_tip
)

# Save complete matching documentation

results.to_csv(
    folder / "selected_taxonomy.csv",
    index=False
)


# ==========================================
# 11. EXPORT THE NEW SHORT-LABELLED TREE
# ==========================================

# A NEW filename is used to distinguish
# this tree from the previously generated tree.

output_tree = folder / "candidate_subset_SHORT.tree"

tree.write(
    outfile=str(output_tree),
    format=5
)

print("\nShort-labelled tree saved successfully.")


# ==========================================
# 12. VERIFY THE EXPORTED TREE LABELS
# ==========================================

# Reopen the newly saved tree to verify
# that the correct labels were exported.

verified_tree = Tree(
    str(output_tree),
    format=5
)

expected_labels = set(genome_to_tip.values())

exported_labels = set(
    verified_tree.get_leaf_names()
)

if exported_labels != expected_labels:

    raise ValueError(
        "The exported tree labels do not match "
        "the expected short labels."
    )

print("\n--- VERIFYING NEW TREE LABELS ---")

for leaf in verified_tree.iter_leaves():

    print(leaf.name.replace("_", " "))

print("\nTree label verification successful.")

print("\nNew tree saved to:")

print(output_tree.resolve())


# ==========================================
# 13. CREATE THE CANDIDATE TAXONOMY TABLE
# ==========================================

table_records = []

for _, row in candidates.iterrows():

    candidate_id = int(
        row["FASTA candidate #"]
    )

    lowest_taxon = "Unclassified"
    lowest_rank = "Unclassified"

    # Find the most specific classified taxonomy
    # from the original Excel spreadsheet

    for rank in search_ranks:

        taxon = clean_taxon(row[rank])

        if taxon is None:
            continue

        lowest_taxon = taxon
        lowest_rank = rank

        break

    # Retrieve the actual GTDB match

    match = results[
        results["Label"] == f"Candidate_{candidate_id}"
    ].iloc[0]

    # Determine whether the candidate is in the tree

    if match["Match_level"] == "Unmatched":

        tree_status = "Not included"

    else:

        tree_status = "Included"

    # Record original and matched taxonomy

    table_records.append({

        "Candidate": candidate_id,

        "Taxonomic assignment": lowest_taxon,

        "Taxonomic rank": lowest_rank,

        "GTDB matched taxon": match["Matched_taxon"],

        "GTDB match rank": match["Match_level"],

        "Representative species": match["GTDB_species"],

        "Genome ID": match["Genome_ID"],

        "Tree tip": match["Tree_tip"],

        "Tree status": tree_status

    })


# Convert records into a dataframe

taxonomy_table = pd.DataFrame(table_records)

taxonomy_table = taxonomy_table.sort_values(
    "Candidate"
)


# ==========================================
# 14. EXPORT THE DETAILED TAXONOMY TABLE
# ==========================================

taxonomy_table.to_excel(
    folder / "candidate_taxonomy_table.xlsx",
    index=False
)

print("\nDetailed taxonomy table saved.")


# ==========================================
# 15. EXPORT THE SIMPLIFIED FIGURE TABLE
# ==========================================

# Only retain the information needed
# for the table alongside the tree.

figure_table = taxonomy_table[
    [
        "Candidate",
        "Taxonomic assignment",
        "Taxonomic rank"
    ]
].copy()

figure_table.to_excel(
    folder / "figure_taxonomy_table.xlsx",
    index=False
)

print("Simplified figure taxonomy table saved.")


# ==========================================
# 16. PRINT FINAL SUMMARY
# ==========================================

print("\n==========================================")
print("             FINISHED")
print("==========================================")

matched = results[
    results["Match_level"] != "Unmatched"
]

unmatched = results[
    results["Match_level"] == "Unmatched"
]

print(
    f"Total requested organisms: {len(results)}"
)

print(
    f"Successfully matched: {len(matched)}"
)

print(
    f"Unmatched organisms: {len(unmatched)}"
)

print(
    f"Unique tree tips: {len(selected)}"
)


# Print reference genus results

print("\n--- REFERENCE GENERA ---")

print(
    reference_results[
        [
            "Label",
            "Match_level",
            "Matched_taxon",
            "GTDB_species"
        ]
    ].to_string(index=False)
)


# Print candidate taxonomy table

print("\n--- CANDIDATE TAXONOMY TABLE ---")

print(
    figure_table.to_string(index=False)
)


# Print taxonomic matching resolution

print("\n--- TAXONOMIC MATCH LEVELS ---")

print(
    results["Match_level"].value_counts()
)


# Print unmatched organisms

if not unmatched.empty:

    print("\n--- UNMATCHED ORGANISMS ---")

    print(
        unmatched["Label"].to_string(index=False)
    )


# Print generated files

print("\n--- OUTPUT FILES ---")

print("1. candidate_subset_SHORT.tree")
print("2. selected_taxonomy.csv")
print("3. candidate_taxonomy_table.xlsx")
print("4. figure_taxonomy_table.xlsx")

print("\n==========================================")

print("UPLOAD THIS NEW FILE TO ITOL:")

print(output_tree.resolve())

print("==========================================")

print(
    "\nUse figure_taxonomy_table.xlsx "
    "alongside your phylogenetic tree."
)


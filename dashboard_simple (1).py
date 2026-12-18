import streamlit as st
import matplotlib.pyplot as plt
from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from difflib import SequenceMatcher

st.set_page_config(page_title="DNA Sequence Analysis Dashboard", page_icon="🧬", layout="wide")


# Function to validate DNA
def validate_dna(dna):

    if dna == "":
        return False

    for base in dna:
        if base not in "ATGC":
            return False

    return True


# Function to validate protein
def validate_protein(protein):

    if protein == "":
        return False

    for amino_acid in protein:
        if amino_acid not in "ACDEFGHIKLMNPQRSTVWY":
            return False

    return True


# Function to plot nucleotide composition as a pie chart
def plot_composition(count_A, count_T, count_G, count_C):

    bases = ["A", "T", "G", "C"]
    counts = [count_A, count_T, count_G, count_C]
    colors = ["green", "red", "orange", "blue"]

    # Keep only the bases that are present (a slice of 0 would look untidy)
    shown_bases = []
    shown_counts = []
    shown_colors = []

    for i in range(4):
        if counts[i] > 0:
            shown_bases.append(bases[i])
            shown_counts.append(counts[i])
            shown_colors.append(colors[i])

    fig, ax = plt.subplots(figsize=(4, 4))

    ax.pie(shown_counts,
           labels=shown_bases,
           autopct="%1.2f%%",
           colors=shown_colors,
           startangle=90)

    ax.set_title("Nucleotide Composition")
    ax.axis("equal")  # makes the pie a perfect circle

    st.pyplot(fig)


# Function 1: DNA Sequence Analysis
def dna_analysis():

    st.header("DNA Sequence Analysis")

    dna = st.text_area("Enter DNA sequence:", value="ATGGCCATTGTAATGGGCCGCTGA").upper().strip()

    if dna == "":
        st.info("Please enter a DNA sequence.")

    elif validate_dna(dna):

        st.success("Valid DNA sequence!")

        # Nucleotide counting
        count_A = dna.count("A")
        count_T = dna.count("T")
        count_G = dna.count("G")
        count_C = dna.count("C")

        # GC content
        total = len(dna)

        gc = ((count_G + count_C) / total) * 100

        # Summary boxes
        col1, col2 = st.columns(2)
        col1.metric("Sequence Length", str(total) + " bases")
        col2.metric("GC Content", str(round(gc, 2)) + " %")

        # Nucleotide counts and composition (table on the left, pie chart on the right)
        left, right = st.columns(2)

        with left:
            st.subheader("Nucleotide Counts and Composition")

            st.table({
                "Nucleotide": ["A", "T", "G", "C"],
                "Count": [count_A, count_T, count_G, count_C],
                "Percentage (%)": [
                    round(count_A / total * 100, 2),
                    round(count_T / total * 100, 2),
                    round(count_G / total * 100, 2),
                    round(count_C / total * 100, 2),
                ],
            })

        with right:
            plot_composition(count_A, count_T, count_G, count_C)

        # Reverse complement
        sequence = Seq(dna)

        st.subheader("Reverse Complement")
        st.code(str(sequence.reverse_complement()), language=None)

        # Protein translation
        coding_dna = dna[:len(dna) - len(dna) % 3]

        protein = Seq(coding_dna).translate()

        st.subheader("Protein Translation")
        st.code(str(protein), language=None)
        st.caption("* means a stop codon")

    else:
        st.error("Invalid DNA sequence! Enter only A, T, G and C.")


# Function 2: Mutation Comparison
def mutation_comparison():

    st.header("Mutation Comparison")

    original = st.text_area("Enter original DNA:", value="ATGGCCATTGTAATGGGCCGCTGA").upper().strip()
    mutated = st.text_area("Enter mutated DNA:", value="ATGGACATTGTAATGGGCCGCTGA").upper().strip()

    if original == "" or mutated == "":
        st.info("Please enter both DNA sequences.")

    elif validate_dna(original) and validate_dna(mutated):

        st.success("Both sequences are valid!")

        # Compare DNA sequences
        matcher = SequenceMatcher(None, original, mutated)

        st.subheader("Mutation Detection")

        found = False

        for tag, i1, i2, j1, j2 in matcher.get_opcodes():

            if tag == "replace":
                found = True
                st.write("**Substitution or replacement:**")
                st.write("Original: `" + original[i1:i2] + "`")
                st.write("Mutated: `" + mutated[j1:j2] + "`")

            elif tag == "insert":
                found = True
                st.write("**Insertion:**")
                st.write("Added bases: `" + mutated[j1:j2] + "`")

            elif tag == "delete":
                found = True
                st.write("**Deletion:**")
                st.write("Removed bases: `" + original[i1:i2] + "`")

        if found == False:
            st.write("No mutation detected.")

        # Compare GC content
        original_gc = (
            (original.count("G") + original.count("C"))
            / len(original)
        ) * 100

        mutated_gc = (
            (mutated.count("G") + mutated.count("C"))
            / len(mutated)
        ) * 100

        st.subheader("GC Content Comparison")

        col1, col2 = st.columns(2)
        col1.metric("Original GC", str(round(original_gc, 2)) + " %")
        col2.metric("Mutated GC", str(round(mutated_gc, 2)) + " %")

        # Translate both sequences
        original_coding = original[:len(original) - len(original) % 3]
        mutated_coding = mutated[:len(mutated) - len(mutated) % 3]

        original_protein = str(Seq(original_coding).translate())
        mutated_protein = str(Seq(mutated_coding).translate())

        st.subheader("Protein Comparison")
        st.write("Original protein: `" + original_protein + "`")
        st.write("Mutated protein: `" + mutated_protein + "`")

        if original_protein == mutated_protein:
            st.write("No change in translated protein.")
        else:
            st.write("Translated protein has changed.")

        # Check possible frameshift
        difference = len(mutated) - len(original)

        st.subheader("Possible Impact")

        if difference % 3 != 0:
            st.warning("Possible frameshift due to net length change.")
        elif difference != 0:
            st.info("Possible addition or removal of whole codons.")
        elif original_protein == mutated_protein:
            st.success("No change in translated protein.")
        else:
            st.warning("Possible amino acid change.")

    else:
        st.error("Invalid DNA sequence! Enter only A, T, G and C.")


# Function 3: Repeated Sequence Detection
def repeated_sequence():

    st.header("Repeated Sequence Detection")

    dna = st.text_area("Enter DNA sequence:", value="ATGCGATGCAATGC").upper().strip()
    length = st.number_input("Enter pattern length:", min_value=1, value=3, step=1)

    if dna == "":
        st.info("Please enter a DNA sequence.")

    elif validate_dna(dna):

        if length > len(dna):
            st.error("Invalid pattern length!")

        else:

            patterns = {}

            # Find patterns
            for i in range(len(dna) - length + 1):

                pattern = dna[i:i + length]

                if pattern not in patterns:
                    patterns[pattern] = []

                patterns[pattern].append(i + 1)

            st.subheader("Repeated DNA Patterns")

            # Collect the repeated patterns to show in a table
            names = []
            frequencies = []
            positions = []

            for pattern in patterns:

                if len(patterns[pattern]) > 1:

                    names.append(pattern)
                    frequencies.append(len(patterns[pattern]))
                    positions.append(str(patterns[pattern]))

            if len(names) == 0:
                st.write("No repeated patterns found.")
            else:
                st.table({
                    "Pattern": names,
                    "Frequency": frequencies,
                    "Starting positions": positions,
                })

    else:
        st.error("Invalid DNA sequence! Enter only A, T, G and C.")


# Function 4: Protein Sequence Analysis
def protein_analysis():

    st.header("Protein Sequence Analysis")

    # "*" (stop codon from translation) is removed automatically
    protein = st.text_input("Enter protein sequence:", value="MKTAYIAKQR").upper().strip().replace("*", "")

    if protein == "":
        st.info("Please enter a protein sequence.")

    elif validate_protein(protein):

        st.success("Valid protein sequence!")

        # Highest number of times any single amino acid appears
        highest = max(protein.count(a) for a in protein)

        if highest == 1:
            frequent_text = "None (no amino acid is repeated)"
        else:
            # All amino acids that appear the highest number of times
            frequent = sorted(a for a in set(protein) if protein.count(a) == highest)
            frequent_text = ", ".join(frequent) + " (" + str(highest) + " times)"

        weight = ProteinAnalysis(protein).molecular_weight()

        col1, col2, col3 = st.columns(3)
        col1.metric("Protein Length", str(len(protein)) + " amino acids")
        col2.metric("Most Frequent Amino Acid", frequent_text)
        col3.metric("Molecular Weight", str(round(weight, 2)) + " Da")

    else:
        st.error("Invalid protein sequence! Use only the 20 standard amino acid letters.")


# Main Menu
st.title("🧬 DNA Sequence Analysis Dashboard")

st.sidebar.title("DNA SEQUENCE ANALYSIS PROJECT")

choice = st.sidebar.radio(
    "Choose an option:",
    [
        "1. DNA Sequence Analysis",
        "2. Mutation Comparison",
        "3. Repeated Sequence Detection",
        "4. Protein Sequence Analysis",
    ],
)

if choice == "1. DNA Sequence Analysis":
    dna_analysis()

elif choice == "2. Mutation Comparison":
    mutation_comparison()

elif choice == "3. Repeated Sequence Detection":
    repeated_sequence()

elif choice == "4. Protein Sequence Analysis":
    protein_analysis()

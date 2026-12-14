
# ==========================================
# DNA SEQUENCE ANALYSER
# A Beginner Bioinformatics Project
# ==========================================

# PART 1: DNA sequence validation

def validate_sequence(sequence):

    valid_bases = "ATGC"

    if not sequence:
        return False

    for base in sequence:
        if base not in valid_bases:
            return False

    return True


# PART 2: Count nucleotides

def count_nucleotides(sequence):

    counts = {
        "A": sequence.count("A"),
        "T": sequence.count("T"),
        "G": sequence.count("G"),
        "C": sequence.count("C")
    }

    return counts


# PART 3: Calculate GC content

def calculate_gc_content(sequence):

    gc_count = sequence.count("G") + sequence.count("C")

    gc_percentage = (gc_count / len(sequence)) * 100

    return gc_percentage


# PART 4: Generate complementary DNA strand

def complementary_strand(sequence):

    complement = {
        "A": "T",
        "T": "A",
        "G": "C",
        "C": "G"
    }

    result = ""

    for base in sequence:
        result += complement[base]

    return result


# PART 5: Generate reverse complement

def reverse_complement(sequence):

    return complementary_strand(sequence)[::-1]


# PART 6: Transcribe DNA into RNA

def transcribe_to_rna(sequence):

    rna = sequence.replace("T", "U")

    return rna


# PART 7: Translate RNA into protein

def translate_rna(rna):

    genetic_code = {
        "UUU": "Phe", "UUC": "Phe",
        "UUA": "Leu", "UUG": "Leu",
        "UCU": "Ser", "UCC": "Ser",
        "UCA": "Ser", "UCG": "Ser",
        "UAU": "Tyr", "UAC": "Tyr",
        "UAA": "STOP", "UAG": "STOP",
        "UGU": "Cys", "UGC": "Cys",
        "UGA": "STOP", "UGG": "Trp",

        "CUU": "Leu", "CUC": "Leu",
        "CUA": "Leu", "CUG": "Leu",
        "CCU": "Pro", "CCC": "Pro",
        "CCA": "Pro", "CCG": "Pro",
        "CAU": "His", "CAC": "His",
        "CAA": "Gln", "CAG": "Gln",
        "CGU": "Arg", "CGC": "Arg",
        "CGA": "Arg", "CGG": "Arg",

        "AUU": "Ile", "AUC": "Ile",
        "AUA": "Ile", "AUG": "Met",
        "ACU": "Thr", "ACC": "Thr",
        "ACA": "Thr", "ACG": "Thr",
        "AAU": "Asn", "AAC": "Asn",
        "AAA": "Lys", "AAG": "Lys",
        "AGU": "Ser", "AGC": "Ser",
        "AGA": "Arg", "AGG": "Arg",

        "GUU": "Val", "GUC": "Val",
        "GUA": "Val", "GUG": "Val",
        "GCU": "Ala", "GCC": "Ala",
        "GCA": "Ala", "GCG": "Ala",
        "GAU": "Asp", "GAC": "Asp",
        "GAA": "Glu", "GAG": "Glu",
        "GGU": "Gly", "GGC": "Gly",
        "GGA": "Gly", "GGG": "Gly"
    }

    protein = []

    for i in range(0, len(rna) - 2, 3):

        codon = rna[i:i+3]

        amino_acid = genetic_code[codon]

        if amino_acid == "STOP":
            protein.append("STOP")
            break

        protein.append(amino_acid)

    return protein


# PART 8: Main program

print("=" * 45)
print("       DNA SEQUENCE ANALYSER")
print("=" * 45)

sequence = input("Enter your DNA sequence: ")

sequence = sequence.upper().replace(" ", "")

if validate_sequence(sequence):

    print("\nDNA sequence is valid!")

    print("\nOriginal DNA Sequence:")
    print(sequence)

    print("\nSequence Length:", len(sequence))

    print("\nNucleotide Count:")
    counts = count_nucleotides(sequence)

    for base, count in counts.items():
        print(base, ":", count)

    print("\nGC Content:")
    print(round(calculate_gc_content(sequence), 2), "%")

    print("\nComplementary DNA Strand:")
    print(complementary_strand(sequence))

    print("\nReverse Complement:")
    print(reverse_complement(sequence))

    print("\nRNA Transcription:")
    rna = transcribe_to_rna(sequence)
    print(rna)

    print("\nProtein Translation:")
    protein = translate_rna(rna)
    print(" - ".join(protein) if protein else "No complete codons")

else:

    print("\nInvalid DNA sequence!")
    print("Please enter only A, T, G and C.")

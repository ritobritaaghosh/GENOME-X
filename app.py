
import streamlit as st
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
from collections import Counter

# --------------------------------------------------
# PAGE CONFIGURATION
# --------------------------------------------------

st.set_page_config(
    page_title="GENOME-X | DNA Analysis Suite",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# --------------------------------------------------
# PROFESSIONAL DARK THEME
# --------------------------------------------------

st.markdown("""
<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700;800&display=swap');

html, body, [class*="css"] {
    font-family: 'Inter', sans-serif;
}

.stApp {
    background: linear-gradient(135deg, #07111f 0%, #0b1728 55%, #101f32 100%);
    color: #e5edf7;
}

[data-testid="stSidebar"] {
    background: #091525;
    border-right: 1px solid #20364d;
}

[data-testid="stHeader"] {
    background: transparent;
}

.block-container {
    padding-top: 2rem;
    padding-bottom: 3rem;
    max-width: 1450px;
}

.hero {
    background: linear-gradient(110deg, #102b43, #123d4c, #123247);
    border: 1px solid #246078;
    border-radius: 20px;
    padding: 32px;
    margin-bottom: 28px;
}

.hero-label {
    color: #55d6c2;
    font-size: 12px;
    font-weight: 800;
    letter-spacing: 3px;
}

.hero h1 {
    color: #f1f7ff;
    font-size: 42px;
    font-weight: 800;
    margin: 8px 0;
}

.hero p {
    color: #b8ccdf;
    font-size: 15px;
    margin-bottom: 0;
}

.section-title {
    color: #e8f3ff;
    font-size: 21px;
    font-weight: 700;
    margin-top: 22px;
    margin-bottom: 12px;
}

.metric-card {
    background: linear-gradient(145deg, #13283e, #102236);
    border: 1px solid #27435c;
    border-radius: 15px;
    padding: 19px;
    min-height: 112px;
}

.metric-label {
    color: #9eb5ca;
    font-size: 12px;
    font-weight: 600;
    text-transform: uppercase;
    letter-spacing: 1px;
}

.metric-value {
    color: #61dfcb;
    font-size: 29px;
    font-weight: 800;
    margin-top: 8px;
}

.metric-unit {
    color: #9eb5ca;
    font-size: 12px;
}

.info-card {
    background: #10243a;
    border: 1px solid #28445e;
    border-radius: 13px;
    padding: 18px;
    margin-bottom: 12px;
}

.info-card h4 {
    color: #65dfcd;
    margin-top: 0;
}

.info-card p {
    color: #c2d1df;
    font-size: 14px;
}

.stButton > button {
    background: linear-gradient(90deg, #0f9f91, #18b8a4);
    color: white;
    border: none;
    border-radius: 10px;
    font-weight: 700;
    min-height: 46px;
}

.stButton > button:hover {
    background: linear-gradient(90deg, #13b6a6, #35d6c0);
    color: white;
    border: none;
}

div[data-testid="stTabs"] button {
    color: #b7cadc;
}

div[data-testid="stTabs"] button[aria-selected="true"] {
    color: #5de0ca;
}

.stTextArea textarea {
    background: #0d1e30;
    color: #e8f3ff;
    border: 1px solid #35516b;
    border-radius: 10px;
}

.stSelectbox div[data-baseweb="select"] > div {
    background: #10243a;
}

hr {
    border-color: #29445c;
}

.footer {
    text-align: center;
    color: #718ba3;
    font-size: 12px;
    padding: 28px 0 10px;
}
</style>
""", unsafe_allow_html=True)

# --------------------------------------------------
# BIOINFORMATICS FUNCTIONS
# --------------------------------------------------

def clean_sequence(sequence):
    return "".join(sequence.upper().split())

def validate_sequence(sequence):
    allowed = set("ATGCN")
    return all(base in allowed for base in sequence)

def reverse_complement(sequence):
    mapping = str.maketrans("ATGCN", "TACGN")
    return sequence.translate(mapping)[::-1]

def nucleotide_counts(sequence):
    return Counter(sequence)

def gc_content(sequence):
    valid = [b for b in sequence if b in "ATGC"]
    if not valid:
        return 0
    return ((valid.count("G") + valid.count("C")) / len(valid)) * 100

def at_content(sequence):
    valid = [b for b in sequence if b in "ATGC"]
    if not valid:
        return 0
    return ((valid.count("A") + valid.count("T")) / len(valid)) * 100

def sliding_gc(sequence, window=10):
    positions = []
    values = []

    if len(sequence) < window:
        return pd.DataFrame(columns=["Position", "GC Content"])

    for i in range(len(sequence) - window + 1):
        fragment = sequence[i:i + window]
        valid = [b for b in fragment if b in "ATGC"]

        if valid:
            gc = ((valid.count("G") + valid.count("C")) / len(valid)) * 100
            positions.append(i + 1)
            values.append(gc)

    return pd.DataFrame({
        "Position": positions,
        "GC Content": values
    })

def gc_skew(sequence, window=10):
    positions = []
    values = []

    if len(sequence) < window:
        return pd.DataFrame(columns=["Position", "GC Skew"])

    for i in range(len(sequence) - window + 1):
        fragment = sequence[i:i + window]
        g = fragment.count("G")
        c = fragment.count("C")

        skew = (g - c) / (g + c) if (g + c) else 0
        positions.append(i + 1)
        values.append(skew)

    return pd.DataFrame({
        "Position": positions,
        "GC Skew": values
    })

CODON_TABLE = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W',
    'CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R',
    'GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'GGT':'G','GGC':'G','GGA':'G','GGG':'G'
}

def translate_sequence(sequence):
    protein = ""
    for i in range(0, len(sequence) - 2, 3):
        codon = sequence[i:i + 3]
        amino_acid = CODON_TABLE.get(codon, "X")
        if amino_acid == "*":
            break
        protein += amino_acid
    return protein

def find_orfs(sequence):
    results = []
    strands = {
        "+": sequence,
        "-": reverse_complement(sequence)
    }

    stop_codons = {"TAA", "TAG", "TGA"}

    for strand, seq in strands.items():
        for frame in range(3):
            i = frame

            while i <= len(seq) - 3:
                if seq[i:i + 3] == "ATG":
                    start = i
                    j = i

                    while j <= len(seq) - 3:
                        codon = seq[j:j + 3]

                        if codon in stop_codons:
                            results.append({
                                "Strand": strand,
                                "Frame": f"+{frame + 1}" if strand == "+" else f"-{frame + 1}",
                                "Start": start + 1,
                                "End": j + 3,
                                "Length (bp)": j + 3 - start,
                                "Protein": translate_sequence(seq[start:j + 3])
                            })
                            break

                        j += 3

                i += 3

    return pd.DataFrame(results)

def six_frame_analysis(sequence):
    reverse = reverse_complement(sequence)
    frames = {}

    for i in range(3):
        frames[f"Forward Frame +{i + 1}"] = translate_sequence(sequence[i:])
        frames[f"Reverse Frame -{i + 1}"] = translate_sequence(reverse[i:])

    return frames

def parse_fasta(text):
    records = {}
    current_name = None
    current_sequence = []

    for line in text.splitlines():
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            if current_name is not None:
                records[current_name] = "".join(current_sequence)

            current_name = line[1:].strip()
            current_sequence = []
        elif current_name is not None:
            current_sequence.append(line)

    if current_name is not None:
        records[current_name] = "".join(current_sequence)

    return records

def find_motifs(sequence, motif):
    motif = clean_sequence(motif)
    positions = []
    if not motif:
        return positions

    start = 0
    while True:
        position = sequence.find(motif, start)
        if position == -1:
            break
        positions.append(position + 1)
        start = position + 1

    return positions

# --------------------------------------------------
# SIDEBAR
# --------------------------------------------------

with st.sidebar:
    st.markdown("## 🧬 GENOME-X")
    st.caption("BIOINFORMATICS TOOLKIT")
    st.divider()

    st.markdown("### Navigation")
    st.markdown("""
    - 🧪 Sequence Analysis
    - 📊 GC Analytics
    - 🧬 ORF Detection
    - 🔎 Motif Search
    - 🧫 Protein Translation
    """)

    st.divider()
    st.markdown("### About the project")
    st.caption(
        "GENOME-X is an educational DNA sequence analysis "
        "and bioinformatics toolkit."
    )

    st.markdown("### Version")
    st.caption("Version 2.0 | 2026")

# --------------------------------------------------
# HERO HEADER
# --------------------------------------------------

st.markdown("""
<div class="hero">
    <div class="hero-label">BIOINFORMATICS • GENOMIC DATA • SEQUENCE ANALYSIS</div>
    <h1>GENOME-X</h1>
    <p>DNA Sequence Analysis & Bioinformatics Toolkit</p>
</div>
""", unsafe_allow_html=True)

# --------------------------------------------------
# INPUT SECTION
# --------------------------------------------------

st.markdown('<div class="section-title">01 / Sequence Input</div>', unsafe_allow_html=True)

input_mode = st.radio(
    "Choose your input method",
    ["Manual DNA Entry", "Upload FASTA File"],
    horizontal=True
)

sequence = ""

if input_mode == "Manual DNA Entry":
    sequence = st.text_area(
        "Enter your DNA sequence",
        value="ATGCGTACCTGATGAAATAG",
        height=130,
        placeholder="Example: ATGCGTACCTGATGAAATAG"
    )

else:
    uploaded_file = st.file_uploader(
        "Upload a FASTA file",
        type=["fasta", "fa", "txt"]
    )

    if uploaded_file is not None:
        fasta_text = uploaded_file.getvalue().decode("utf-8")
        records = parse_fasta(fasta_text)

        if records:
            selected_record = st.selectbox(
                "Select a FASTA record",
                list(records.keys())
            )
            sequence = records[selected_record]
        else:
            st.warning("No valid FASTA records were found.")

sequence = clean_sequence(sequence)

analyse_button = st.button(
    "🔬 Analyse DNA Sequence",
    type="primary",
    use_container_width=True
)

# --------------------------------------------------
# ANALYSIS
# --------------------------------------------------

if analyse_button:

    if not sequence:
        st.error("Please enter or upload a DNA sequence.")

    elif not validate_sequence(sequence):
        st.error("Invalid DNA sequence. Only A, T, G, C and N are allowed.")

    else:
        counts = nucleotide_counts(sequence)
        gc = gc_content(sequence)
        at = at_content(sequence)
        length = len(sequence)
        unknown = counts.get("N", 0)

        st.success("Sequence successfully validated and analysed.")

        # METRICS
        st.markdown(
            '<div class="section-title">02 / Sequence Overview</div>',
            unsafe_allow_html=True
        )

        metric_data = [
            ("SEQUENCE LENGTH", f"{length:,}", "base pairs"),
            ("GC CONTENT", f"{gc:.2f}%", "guanine + cytosine"),
            ("AT CONTENT", f"{at:.2f}%", "adenine + thymine"),
            ("UNKNOWN BASES", f"{unknown:,}", "ambiguous bases")
        ]

        cols = st.columns(4)

        for col, (label, value, unit) in zip(cols, metric_data):
            with col:
                st.markdown(f"""
                <div class="metric-card">
                    <div class="metric-label">{label}</div>
                    <div class="metric-value">{value}</div>
                    <div class="metric-unit">{unit}</div>
                </div>
                """, unsafe_allow_html=True)

        # NUCLEOTIDE COMPOSITION
        st.markdown(
            '<div class="section-title">03 / Nucleotide Composition</div>',
            unsafe_allow_html=True
        )

        col1, col2 = st.columns([1, 1])

        with col1:
            composition = pd.DataFrame({
                "Nucleotide": ["A", "T", "G", "C", "N"],
                "Count": [counts.get(b, 0) for b in ["A", "T", "G", "C", "N"]]
            })

            fig = px.pie(
                composition,
                names="Nucleotide",
                values="Count",
                hole=0.58,
                title="Base Distribution"
            )

            fig.update_layout(
                template="plotly_dark",
                paper_bgcolor="rgba(0,0,0,0)",
                plot_bgcolor="rgba(0,0,0,0)",
                font_color="#dceaf7"
            )

            st.plotly_chart(fig, use_container_width=True)

        with col2:
            fig_bar = px.bar(
                composition,
                x="Nucleotide",
                y="Count",
                color="Nucleotide",
                title="Nucleotide Count",
                text="Count"
            )

            fig_bar.update_layout(
                template="plotly_dark",
                paper_bgcolor="rgba(0,0,0,0)",
                plot_bgcolor="rgba(0,0,0,0)",
                showlegend=False,
                font_color="#dceaf7"
            )

            st.plotly_chart(fig_bar, use_container_width=True)

        # GC ANALYTICS
        st.markdown(
            '<div class="section-title">04 / GC Analytics</div>',
            unsafe_allow_html=True
        )

        window = st.slider(
            "Sliding window size",
            min_value=5,
            max_value=max(5, min(500, length)),
            value=min(10, max(5, length)),
            step=1
        )

        gc_df = sliding_gc(sequence, window)

        if not gc_df.empty:
            fig_gc = px.line(
                gc_df,
                x="Position",
                y="GC Content",
                title=f"Sliding Window GC Content ({window} bp)",
                markers=False
            )

            fig_gc.update_traces(line=dict(width=2))
            fig_gc.update_layout(
                template="plotly_dark",
                paper_bgcolor="rgba(0,0,0,0)",
                plot_bgcolor="rgba(0,0,0,0)",
                font_color="#dceaf7",
                yaxis_title="GC Content (%)",
                xaxis_title="Sequence Position"
            )

            st.plotly_chart(fig_gc, use_container_width=True)

        else:
            st.info("Sequence is shorter than the selected window.")

        skew_df = gc_skew(sequence, window)

        if not skew_df.empty:
            fig_skew = px.line(
                skew_df,
                x="Position",
                y="GC Skew",
                title="GC Skew Analysis"
            )

            fig_skew.update_layout(
                template="plotly_dark",
                paper_bgcolor="rgba(0,0,0,0)",
                plot_bgcolor="rgba(0,0,0,0)",
                font_color="#dceaf7"
            )

            st.plotly_chart(fig_skew, use_container_width=True)

        # ORF DETECTION
        st.markdown(
            '<div class="section-title">05 / Open Reading Frame Detection</div>',
            unsafe_allow_html=True
        )

        orfs = find_orfs(sequence)

        if not orfs.empty:
            st.dataframe(
                orfs.drop(columns=["Protein"]),
                use_container_width=True,
                hide_index=True
            )

            with st.expander("View predicted ORF protein sequences"):
                for index, row in orfs.iterrows():
                    st.write(
                        f"{row['Frame']} | "
                        f"Start: {row['Start']} | "
                        f"End: {row['End']}"
                    )
                    st.code(row["Protein"])

        else:
            st.info("No complete ATG-to-stop ORFs were detected.")

        st.caption(
            "ORF coordinates on the reverse strand refer to the "
            "reverse-complement sequence. These are candidate ORFs, "
            "not confirmed genes."
        )

        # MOTIF SEARCH
        st.markdown(
            '<div class="section-title">06 / DNA Motif Search</div>',
            unsafe_allow_html=True
        )

        motif = st.text_input(
            "Enter a DNA motif to search for",
            value="ATG",
            max_chars=30
        )

        if motif:
            motif = clean_sequence(motif)

            if not validate_sequence(motif):
                st.warning("Motif must contain only A, T, G, C or N.")
            else:
                positions = find_motifs(sequence, motif)

                st.metric("Motif occurrences", len(positions))

                if positions:
                    st.write("Positions (1-based):")
                    st.code(", ".join(map(str, positions)))
                else:
                    st.info("Motif not found in the sequence.")

        # TRANSLATION
        st.markdown(
            '<div class="section-title">07 / Translation & Reading Frames</div>',
            unsafe_allow_html=True
        )

        tab1, tab2, tab3, tab4 = st.tabs([
            "Complementary DNA",
            "Reverse Complement",
            "RNA Transcription",
            "Protein Translation"
        ])

        with tab1:
            st.write("Complementary DNA sequence")
            st.code(sequence.translate(str.maketrans("ATGCN", "TACGN")))

        with tab2:
            st.write("Reverse complement sequence")
            st.code(reverse_complement(sequence))

        with tab3:
            st.write("RNA sequence")
            st.code(sequence.replace("T", "U"))

        with tab4:
            protein = translate_sequence(sequence)
            st.write("Protein sequence (reading frame +1)")
            st.code(protein if protein else "No complete codon available.")

        st.markdown("### Six Reading Frames")

        frames = six_frame_analysis(sequence)

        for frame_name, protein in frames.items():
            with st.expander(frame_name):
                st.code(protein if protein else "No amino acids available.")

        # DOWNLOAD REPORTS
        st.markdown(
            '<div class="section-title">08 / Export Analysis</div>',
            unsafe_allow_html=True
        )

        report = f"""
GENOME-X DNA ANALYSIS REPORT
================================

Sequence Length: {length} bp
GC Content: {gc:.2f}%
AT Content: {at:.2f}%
Unknown Bases: {unknown}

NUCLEOTIDE COUNTS
A: {counts.get('A', 0)}
T: {counts.get('T', 0)}
G: {counts.get('G', 0)}
C: {counts.get('C', 0)}
N: {counts.get('N', 0)}

REVERSE COMPLEMENT
{reverse_complement(sequence)}

RNA TRANSCRIPTION
{sequence.replace('T', 'U')}

PROTEIN TRANSLATION (+1)
{translate_sequence(sequence)}

ORF COUNT
{len(orfs)}

Note: This is an educational sequence analysis report.
Predicted ORFs are not confirmed genes.
"""

        col1, col2 = st.columns(2)

        with col1:
            st.download_button(
                "⬇ Download TXT Report",
                data=report,
                file_name="GENOME_X_Report.txt",
                mime="text/plain",
                use_container_width=True
            )

        with col2:
            st.download_button(
                "⬇ Download Nucleotide Data CSV",
                data=composition.to_csv(index=False),
                file_name="GENOME_X_Nucleotide_Data.csv",
                mime="text/csv",
                use_container_width=True
            )

        st.success("Analysis complete. Your GENOME-X report is ready.")

else:
    st.markdown("""
    <div class="info-card">
        <h4>Welcome to GENOME-X</h4>
        <p>
        Enter a DNA sequence manually or upload a FASTA file.
        Click Analyse DNA Sequence to explore nucleotide composition,
        GC analytics, GC skew, ORF candidates, motif locations,
        reading frames and protein translation.
        </p>
    </div>
    """, unsafe_allow_html=True)

# --------------------------------------------------
# FOOTER
# --------------------------------------------------

st.markdown("""
<div class="footer">
    GENOME-X | DNA SEQUENCE ANALYSIS & BIOINFORMATICS TOOLKIT<br>
    Educational Project • Built with Python, Streamlit, Pandas & Plotly
</div>
""", unsafe_allow_html=True)

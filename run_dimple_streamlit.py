# RUN DIMPLE — Streamlit GUI
# Converted from tkinter.

import streamlit as st
import ast
import os
import sys
import re
import tempfile
import pathlib
from io import StringIO
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import textwrap
import io
import zipfile
import logging
import traceback

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)
PLATE_SPECS = {
    '384PP': {
        'dead_volume_uL': 25,
        'max_volume_uL': 55,
        'liquid_class': '384PP_AQ_BP'
    },
    '384LDVPlus': {
        'dead_volume_uL': 6,
        'max_volume_uL': 13,
        'liquid_class': '384LDV_Plus_AQ_GP'
    }
}
ROWS96 = 'ABCDEFGH'
COLS96 = range(1, 13)
# Preferentially assign by column: A1, B1, ..., H1, A2, B2...
WELLS96 = [r + str(c) for c in COLS96 for r in ROWS96]
# ── Page config ───────────────────────────────────────────────────────────────
st.set_page_config(
    page_title="DIMPLE – Deep Indel Missense Programmable Library Engineering",
    layout="centered",
)

# ── Codon tables (constants, never mutated) ───────────────────────────────────
ECOLI_USAGE = {
    'TTT': 0.58, 'TTC': 0.42, 'TTA': 0.14, 'TTG': 0.13,
    'TAT': 0.59, 'TAC': 0.41, 'TAA': 0.61, 'TAG': 0.09,
    'CTT': 0.12, 'CTC': 0.1,  'CTA': 0.04, 'CTG': 0.47,
    'CAT': 0.57, 'CAC': 0.43, 'CAA': 0.34, 'CAG': 0.66,
    'ATT': 0.49, 'ATC': 0.39, 'ATA': 0.11, 'ATG': 1,
    'AAT': 0.49, 'AAC': 0.51, 'AAA': 0.74, 'AAG': 0.26,
    'GTT': 0.28, 'GTC': 0.2,  'GTA': 0.17, 'GTG': 0.35,
    'GAT': 0.63, 'GAC': 0.37, 'GAA': 0.68, 'GAG': 0.32,
    'TCT': 0.17, 'TCC': 0.15, 'TCA': 0.14, 'TCG': 0.14,
    'TGT': 0.46, 'TGC': 0.54, 'TGA': 0.3,  'TGG': 1,
    'CCT': 0.18, 'CCC': 0.13, 'CCA': 0.2,  'CCG': 0.49,
    'CGT': 0.36, 'CGC': 0.36, 'CGA': 0.07, 'CGG': 0.11,
    'ACT': 0.19, 'ACC': 0.4,  'ACA': 0.17, 'ACG': 0.25,
    'AGT': 0.16, 'AGC': 0.25, 'AGA': 0.07, 'AGG': 0.04,
    'GCT': 0.18, 'GCC': 0.26, 'GCA': 0.23, 'GCG': 0.33,
    'GGT': 0.35, 'GGC': 0.37, 'GGA': 0.13, 'GGG': 0.15,
}

HUMAN_USAGE = {
    'TTT': 0.45, 'TTC': 0.55, 'TTA': 0.07, 'TTG': 0.13,
    'TAT': 0.43, 'TAC': 0.57, 'TAA': 0.28, 'TAG': 0.2,
    'CTT': 0.13, 'CTC': 0.2,  'CTA': 0.07, 'CTG': 0.41,
    'CAT': 0.41, 'CAC': 0.59, 'CAA': 0.25, 'CAG': 0.75,
    'ATT': 0.36, 'ATC': 0.48, 'ATA': 0.16, 'ATG': 1,
    'AAT': 0.46, 'AAC': 0.54, 'AAA': 0.42, 'AAG': 0.58,
    'GTT': 0.18, 'GTC': 0.24, 'GTA': 0.11, 'GTG': 0.47,
    'GAT': 0.46, 'GAC': 0.54, 'GAA': 0.42, 'GAG': 0.58,
    'TCT': 0.18, 'TCC': 0.22, 'TCA': 0.15, 'TCG': 0.06,
    'TGT': 0.45, 'TGC': 0.55, 'TGA': 0.52, 'TGG': 1,
    'CCT': 0.28, 'CCC': 0.33, 'CCA': 0.27, 'CCG': 0.11,
    'CGT': 0.08, 'CGC': 0.19, 'CGA': 0.11, 'CGG': 0.21,
    'ACT': 0.24, 'ACC': 0.36, 'ACA': 0.28, 'ACG': 0.12,
    'AGT': 0.15, 'AGC': 0.24, 'AGA': 0.2,  'AGG': 0.2,
    'GCT': 0.26, 'GCC': 0.4,  'GCA': 0.23, 'GCG': 0.11,
    'GGT': 0.16, 'GGC': 0.34, 'GGA': 0.25, 'GGG': 0.25,
}

# ── Session-state defaults (first load only) ──────────────────────────────────
def _init(key, value):
    if key not in st.session_state:
        st.session_state[key] = value

_init("custom_mutations_text",
      "Positions:Mutations\n1-10:All\n11-20:A,C,D,E,F,G,H,I,K,L\n33:A,C")
_init("custom_codon_text", str(HUMAN_USAGE))
_init("run_status", None)
_init("run_message", None)
_init("fasta_preview", None)   # stores parsed header info for live feedback

# ── Helpers ───────────────────────────────────────────────────────────────────

class EntryShim:
    """
    DIMPLE stores DIMPLE.handle as a tkinter Entry widget and calls .get() on
    it internally. This shim replicates that interface for non-tkinter contexts.
    """
    def __init__(self, value: str):
        self._value = value

    def get(self) -> str:
        return self._value

    def __len__(self) -> int:
        return len(self._value)

    def __str__(self) -> str:
        return self._value

    def __iter__(self):
        return iter(self._value)



def parse_fasta_headers(raw_bytes: bytes) -> list[dict]:
    """
    Return a list of dicts with keys: name, start, end, seq_len
    for each record in a FASTA file. start/end are None if not in the header.
    """
    text = raw_bytes.decode("utf-8", errors="replace")
    records = []
    current = None
    seq_len = 0
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if current is not None:
                current["seq_len"] = seq_len
                records.append(current)
            header = line[1:]
            start_match = re.search(r"start:(\d+)", header)
            end_match   = re.search(r"end:(\d+)",   header)
            current = {
                "name":    header.split()[0],
                "header":  header,
                "start":   int(start_match.group(1)) if start_match else None,
                "end":     int(end_match.group(1))   if end_match   else None,
                "seq_len": 0,
            }
            seq_len = 0
        elif line and current is not None:
            seq_len += len(line)
    if current is not None:
        current["seq_len"] = seq_len
        records.append(current)
    return records

# ══════════════════════════════════════════════════════════════════════════════
st.title("DIMPLE")
st.caption("Deep Indel Missense Programmable Library Engineering")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — Input Files
# ══════════════════════════════════════════════════════════════════════════════
st.header("Input Files")

st.info(
    "**DIMPLE requires a FASTA file.** "
    "You may include the full plasmid sequence alongside your gene — DIMPLE uses it to "
    "check for nonspecific amplification.  \n\n"
    "**Important:** each gene's FASTA header must include its ORF boundaries:  \n"
    "`>MyGene start:1 end:897`  \n"
    "where `start` = first base of the first codon (1-based), "
    "`end` = last base of the stop/last codon."
)

gene_file = st.file_uploader("Target Gene FASTA File", type=None, key="gene_file_upload")

# ── Live FASTA header preview ─────────────────────────────────────────────────
fasta_records = []
if gene_file is not None:
    raw = gene_file.read()
    gene_file.seek(0)           # reset so the run block can read it again
    fasta_records = parse_fasta_headers(raw)

    if not fasta_records:
        st.error("No FASTA records found in the uploaded file. Check the file format.")
    else:
        for rec in fasta_records:
            has_coords = rec["start"] is not None and rec["end"] is not None
            if has_coords:
                st.success(
                    f"**{rec['name']}** — {rec['seq_len']} bp total, "
                    f"ORF: positions {rec['start']}–{rec['end']}"
                )
            else:
                st.warning(
                    f"**{rec['name']}** — {rec['seq_len']} bp, "
                    f"**no start/end coordinates found in header.**  \n"
                    f"Header: `{rec['header']}`  \n"
                    f"DIMPLE will attempt to find the ORF automatically, but for best results "
                    f"add `start:N end:M` to the header (e.g. `>{rec['name']} start:1 end:{rec['seq_len']}`)."
                )

wDir = st.text_input(
    "Output / Working Directory",
    value="",
    placeholder="/path/to/output/directory",
    help="Absolute path where output files will be written. "
         "Leave blank to use a system temp directory (path shown after run).",
)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — Basic Parameters
# ══════════════════════════════════════════════════════════════════════════════
st.header("Basic Parameters")

col1, col2 = st.columns(2)
with col1:
    oligo_len    = st.number_input("Oligo Length", min_value=1, value=230, step=1)
    overlap      = st.number_input(
        "Fragment Overlap (increases automatically when deletions are selected)",
        min_value=0, value=4, step=1,
    )
    barcode_start = st.number_input(
        "Barcode Start Position (3000 total available)",
        min_value=0, max_value=2999, value=0, step=1,
    )
with col2:
    fragment_len         = st.text_input("Fragment Length ('auto' or integer)", value="auto")
    restriction_sequence = st.text_input("Type IIS Restriction Sequence", value="CGTCTC")
    avoid_sequence       = st.text_input(
        "Sequences to Avoid (comma-separated)", value="CGTCTC,GGTCTC"
    )

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — Codon & Amino Acid Options
# ══════════════════════════════════════════════════════════════════════════════
st.header("Codon & Amino Acid Options")

stop_codon = st.checkbox("Include Stop Codons", value=True)
synonymous  = st.checkbox("Include Synonymous Mutations", value=True)

st.subheader("Codon Usage")
codon_mode = st.radio(
    "Codon usage table",
    options=["Human", "E. coli", "Custom"],
    index=0,
    horizontal=True,
    key="codon_mode_radio",
)

if codon_mode == "Custom":
    custom_codon_text = st.text_area(
        "Custom Codon Usage (Python dict literal)",
        value=st.session_state.custom_codon_text,
        height=280,
        key="custom_codon_area",
    )
    st.session_state.custom_codon_text = custom_codon_text
    try:
        _pc = ast.literal_eval(custom_codon_text.strip())
        if not isinstance(_pc, dict):
            st.error("Must be a Python dictionary.")
        else:
            st.success(f"Valid — {len(_pc)} codons.")
    except Exception as _e:
        st.error(f"Cannot parse: {_e}")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — Mutation Types
# ══════════════════════════════════════════════════════════════════════════════
st.header("Mutation Types")
st.caption("At least one mutation type must be selected.")

dis    = st.checkbox("Domain Insertion Scan (DIS)", value=False)
handle = st.text_input(
    "DIS Handle Sequence", value="AGCGGGAGACCGGGGTCTCTGAGC",
    disabled=not dis,
)
st.divider()

delete        = st.checkbox("Deletions", value=False)
deletions_str = st.text_input(
    "Deletion sizes — comma-separated integers (e.g. 3,6)",
    value="3,6", disabled=not delete,
)
st.divider()

insert         = st.checkbox("Insertions", value=False)
insertions_str = st.text_input(
    "Insertion sequences — comma-separated (e.g. GGG,GGGGGG)",
    value="GGG,GGGGGG", disabled=not insert,
)
st.divider()

include_substitutions = st.checkbox("Deep Mutational Scan (substitutions)", value=False)
substitutions_str = st.text_input(
    "Amino acids to substitute — comma-separated 3-letter codes",
    value="Cys,Asp,Ser,Gln,Met,Asn,Pro,Lys,Thr,Phe,Ala,Gly,Ile,Leu,His,Arg,Trp,Val,Glu,Tyr",
    disabled=not include_substitutions,
)
make_double = st.checkbox(
    "Make Double Mutations", value=False, disabled=not include_substitutions,
)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — Custom Mutations
# ══════════════════════════════════════════════════════════════════════════════
st.header("Custom Mutations")
st.markdown(
    "Format: `Positions:Mutations` — one per line.  \n"
    "Examples: `1-10:All` | `33:A,C` | `11-20:A,C,D,E`  \n"
    "*Custom mutations auto-enable Deep Mutational Scan.*"
)

custom_mutations_raw = st.text_area(
    "Custom Mutations",
    value=st.session_state.custom_mutations_text,
    height=180,
    key="custom_mutations_area",
)
st.session_state.custom_mutations_text = custom_mutations_raw

def _parse_preview(raw: str) -> dict:
    result = {}
    lines = raw.strip().split("\n")
    start = 1 if lines and lines[0].strip().lower().startswith("positions") else 0
    for ln in lines[start:]:
        ln = ln.strip()
        if not ln:
            continue
        if ":" not in ln:
            raise ValueError(f"Missing ':' in: {ln!r}")
        pos_part, mut_part = ln.split(":", 1)
        pos_part = pos_part.strip()
        if "-" in pos_part:
            lo, hi = pos_part.split("-", 1)
            for p in range(int(lo), int(hi) + 1):
                result[p] = mut_part.strip()
        else:
            result[int(pos_part)] = mut_part.strip()
    return result

_preview_lines = custom_mutations_raw.strip().split("\n")
_data_only = (
    _preview_lines[1:]
    if _preview_lines and _preview_lines[0].strip().lower().startswith("positions")
    else _preview_lines
)
_has_custom = any(ln.strip() for ln in _data_only)
if _has_custom:
    try:
        _pd = _parse_preview(custom_mutations_raw)
        st.success(f"{len(_pd)} custom position(s) defined.")
    except Exception as _pe:
        st.warning(f"Format issue: {_pe}")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6 — Run
# ══════════════════════════════════════════════════════════════════════════════
add_polyermase = st.checkbox("Include Polymerase in automated assembly", value=False, help="Get Echo to include master mix in assembly")
show_diagnostics = st.checkbox("Show diagnostic logs", value=False, help="Display detailed processing logs for troubleshooting")
st.divider()
st.subheader("Configuration")
col1, col2 = st.columns(2)
with col1:
    source_plate1_type = st.selectbox(
        "SourcePlate1 Type (Template + Water)",
        options=list(PLATE_SPECS.keys()),
        index=0,
        help=f"Select plate type for auto-generated SourcePlate1. "
             f"384PP: {PLATE_SPECS['384PP']['dead_volume_uL']}µL dead volume, "
             f"384LDVPlus: {PLATE_SPECS['384LDVPlus']['dead_volume_uL']}µL dead volume"
    )
with col2:
    # Project name
    project_name = st.text_input("Project Name", value=st.session_state.get("pcr_project_name", ""),
                                 key="pcr_project")
    st.session_state["pcr_project_name"] = project_name
run_clicked = st.button("▶  Run DIMPLE", type="primary", use_container_width=True)

# Persist results across widget-triggered reruns
if not run_clicked and st.session_state.run_status == "ok":
    st.success(st.session_state.run_message)
if not run_clicked and st.session_state.run_status == "error":
    st.error(st.session_state.run_message)

if not run_clicked:
    st.stop()

# ── Everything below only runs on button click ────────────────────────────────
st.session_state.run_status  = None
st.session_state.run_message = None

# ── Validation ────────────────────────────────────────────────────────────────
_errors = []
if not any([delete, insert, include_substitutions, dis, _has_custom]):
    _errors.append("Select at least one mutation type.")
if gene_file is None:
    _errors.append("Upload a Target Gene FASTA File.")
else:
    if not fasta_records:
        _errors.append("No valid FASTA records found in the uploaded file.")
    else:
        missing_coords = [r for r in fasta_records if r["start"] is None or r["end"] is None]
        if missing_coords:
            names = ", ".join(r["name"] for r in missing_coords)
            _errors.append(
                f"The following FASTA record(s) are missing start/end coordinates in their "
                f"headers: **{names}**.  \n"
                f"Please add `start:N end:M` to each header "
                f"(e.g. `>MyGene start:1 end:897`) and re-upload."
            )
if codon_mode == "Custom":
    try:
        _cc = ast.literal_eval(st.session_state.custom_codon_text.strip())
        if not isinstance(_cc, dict):
            _errors.append("Custom codon table must be a Python dict.")
    except Exception as _ce:
        _errors.append(f"Custom codon table parse error: {_ce}")

if _errors:
    for _e in _errors:
        st.error(_e)
    st.stop()

# ── Import DIMPLE ─────────────────────────────────────────────────────────────
try:
    from DIMPLE.DIMPLE import (
        print_all, post_qc, addgene,
        DIMPLE as _DIMPLE,
        generate_DMS_fragments,
    )
    from DIMPLE.utilities import parse_custom_mutations
    from Bio.Seq import Seq
    import DIMPLE.Echo_Functions
    from DIMPLE.Echo_Functions import *
except ImportError as _ie:
    st.error(f"Import error — ensure DIMPLE and Biopython are installed: `{_ie}`")
    st.stop()

# ── Write gene file to temp path ──────────────────────────────────────────────
_suffix = pathlib.Path(gene_file.name).suffix or ".fasta"
_tmp = tempfile.NamedTemporaryFile(delete=False, suffix=_suffix)
try:
    gene_file.seek(0)
    _tmp.write(gene_file.read())
    _tmp.flush()
    gene_file_path = _tmp.name
finally:
    _tmp.close()

# ── Working directory ─────────────────────────────────────────────────────────
if wDir.strip():
    working_dir = wDir.strip().rstrip("/") + "/"
    os.makedirs(working_dir, exist_ok=True)
else:
    working_dir = tempfile.mkdtemp() + "/"

# ── Compute parameters ────────────────────────────────────────────────────────
overlapL = int(overlap)
overlapR = int(overlap)
if delete:
    overlapR = max(int(x) for x in deletions_str.split(",")) + overlapR - 3

_maxfrag = (
    int(fragment_len.strip())
    if fragment_len.strip().lower() != "auto"
    else int(oligo_len) - 62 - overlapL - overlapR
)

if codon_mode == "E. coli":
    _usage = ECOLI_USAGE
elif codon_mode == "Human":
    _usage = HUMAN_USAGE
else:
    _usage = ast.literal_eval(st.session_state.custom_codon_text.strip())

# ── Custom mutations ──────────────────────────────────────────────────────────
_mut_lines = custom_mutations_raw.strip().split("\n")
_mut_data = (
    _mut_lines[1:]
    if _mut_lines and _mut_lines[0].strip().lower().startswith("positions")
    else _mut_lines
)
try:
    final_custom_mutations = parse_custom_mutations(_mut_data)
except Exception:
    final_custom_mutations = {}

effective_dms = include_substitutions or bool(final_custom_mutations)
deletions     = [int(x) for x in deletions_str.split(",")] if delete else False
insertions    = insertions_str.split(",")                   if insert else False

# ── Configure DIMPLE ──────────────────────────────────────────────────────────
_DIMPLE.synth_len      = int(oligo_len)
_DIMPLE.maxfrag        = _maxfrag
_DIMPLE.primerBuffer  += overlapL
_DIMPLE.usage          = _usage
_DIMPLE.barcodeF       = _DIMPLE.barcodeF[int(barcode_start):]
_DIMPLE.barcodeR       = _DIMPLE.barcodeR[int(barcode_start):]
_DIMPLE.cutsite        = Seq(restriction_sequence.strip())
_DIMPLE.avoid_sequence = [Seq(x.strip()) for x in avoid_sequence.split(",")]
_DIMPLE.aminoacids     = substitutions_str.split(",")
_DIMPLE.stop_codon     = stop_codon
_DIMPLE.dms            = effective_dms
_DIMPLE.make_double    = make_double
_DIMPLE.handle         = EntryShim(handle.strip())

# ── Run DIMPLE (stdout goes to terminal for real-time visibility) ─────────────
status_box = st.empty()

try:
    status_box.info("⏳ Step 1/4 — Loading gene file…")
    OLS = addgene(gene_file_path)

    status_box.info("⏳ Step 2/4 — Generating DMS fragments…")
    generate_DMS_fragments(
        OLS,
        overlapL,
        overlapR,
        synonymous,
        final_custom_mutations,
        effective_dms,
        insertions,
        deletions,
        dis,
        working_dir,
    )

    status_box.info("⏳ Step 3/4 — Running post QC…")
    post_qc(OLS)

    status_box.info("⏳ Step 4/4 — Writing output files…")
    print_all(OLS, working_dir)

    status_box.info("⏳ Generating Echo Assembly files")
    template_file = "reaction_list.xlsx"
    primer_file = "primer_list.xlsx"
    st.subheader("Configuration")
    col1, col2 = st.columns(2)
    try:
        # Read input files
        logger.info("Reading template file...")
        if show_diagnostics:
            st.info("Reading template file...")
        df = pd.read_excel(template_file).dropna(how="all")
        logger.info(f"Template file loaded: {len(df)} rows")
        if show_diagnostics:
            st.success(f"Template file loaded: {len(df)} rows")

        logger.info("Reading primer file...")
        if show_diagnostics:
            st.info("Reading primer file...")
        df_primer = pd.read_excel(primer_file).dropna(how="all")
        logger.info(f"Primer file loaded: {len(df_primer)} rows")
        if show_diagnostics:
            st.success(f"Primer file loaded: {len(df_primer)} rows")

        # Validate template columns
        required_cols = [
            "Fragment_name",
            "Template_plasmid",
            "Plasmid_transfer_volume_nL",
            "Primer 1",
            "Primer 2",
            "uL_primer",
            "Water transfer (nL)",
            "Destination well",
        ]
        missing = [c for c in required_cols if c not in df.columns]
        if missing:
            st.error(f"Template missing columns: {missing}")
            st.stop()

        # 96-well layout (column-major)
        wells96 = WELLS96

        # Assign source wells for plasmid and water
        df["Plasmid source well 96"] = wells96[: len(df)]
        df["Water source well 96"] = wells96[: len(df)]

        if add_polyermase:
            df["Polymerase source well 96"] = wells96[: len(df)]

        # 384-well quadrant mappings
        rows384 = list("ABCDEFGHIJKLMNOP")
        cols384 = list(range(1, 25))
        odd = cols384[::2]
        even = cols384[1::2]
        a_rows = rows384[::2]
        b_rows = rows384[1::2]

        wellsQ1 = [r + str(c) for r in a_rows for c in odd]
        wellsQ2 = [r + str(c) for r in a_rows for c in even]
        wellsQ3 = [r + str(c) for r in b_rows for c in odd]

        Q1map = dict(zip(wells96, wellsQ1))
        Q2map = dict(zip(wells96, wellsQ2))
        Q3map = dict(zip(wells96, wellsQ3))

        # Primer file mapping
        logger.info("Validating primer file columns...")
        required_primer_cols = ["Sample", "Well", "Plate_ID", "Plate_Type"]
        missing_primer_cols = [c for c in required_primer_cols if c not in df_primer.columns]
        if missing_primer_cols:
            st.error(f"Primer file must have columns: {required_primer_cols}. Missing: {missing_primer_cols}")
            st.stop()

        # Check for duplicate primer names (excluding NaN/empty wells)
        non_empty_primers = df_primer[df_primer['Sample'].notna()]
        duplicate_primers = non_empty_primers['Sample'].duplicated()
        if duplicate_primers.any():
            dup_samples = non_empty_primers[duplicate_primers]['Sample'].unique().tolist()
            st.error(f"Primer file contains duplicate Sample names: {', '.join(map(str, dup_samples))}")
            logger.error(f"Duplicate primers found: {dup_samples}")
            st.stop()

        # Remove empty wells from primer dataframe
        df_primer = df_primer[df_primer['Sample'].notna()].copy()
        logger.info(f"Filtered to {len(df_primer)} non-empty primer wells")

        # Validate primer plate wells
        logger.info("Validating primer plate wells...")
        is_valid, error_msg, primer_plate_info = validate_plate_wells(df_primer, plate_id_col='Plate_ID',
                                                                      well_col='Well')
        if not is_valid:
            st.error(f"Primer plate validation failed: {error_msg}")
            logger.error(f"Validation error: {error_msg}")
            st.stop()

        # Display plate configuration summary
        logger.info(f"Detected {len(primer_plate_info)} primer plate(s)")
        for pid, info in primer_plate_info.items():
            logger.info(f"  - {pid}: {info['type']}, {info['plate_type']}, {len(info['wells'])} wells")

        # Create a nice visual summary
        st.success("✅ File validation complete!")
        with st.container():
            st.markdown("### 🧪 Plate Configuration")
            col1, col2 = st.columns(2)
            with col1:
                st.markdown(f"**SourcePlate1** (Template + Water)")
                st.write(f"- Type: `{source_plate1_type}`")
                st.write(f"- Dead volume: {PLATE_SPECS[source_plate1_type]['dead_volume_uL']} µL")
                st.write(f"- Liquid class: `{PLATE_SPECS[source_plate1_type]['liquid_class']}`")
            with col2:
                st.markdown(f"**Primer Plates** ({len(primer_plate_info)} detected)")
                for pid, info in primer_plate_info.items():
                    ptype = info['plate_type']
                    st.write(f"- **{pid}**: `{ptype}` ({info['type']}, {len(info['wells'])} wells)")
                    st.write(f"  Liquid class: `{PLATE_SPECS[ptype]['liquid_class']}`")

        df_primer = df_primer.set_index("Sample")
        logger.info("Primer file validation complete")

        #Show validation summary if diagnostics enabled
        if show_diagnostics:
            with st.expander("📊 Input Data Summary"):
                col1, col2 = st.columns(2)
                with col1:
                    st.markdown("**Template File**")
                    st.write(f"- Total PCR reactions: {len(df)}")
                    st.write(f"- Unique templates: {df['Template_plasmid'].nunique()}")
                    st.write(f"- Unique primers (P1): {df['Primer 1'].nunique()}")
                    st.write(f"- Unique primers (P2): {df['Primer 2'].nunique()}")
                with col2:
                    st.markdown("**Primer File**")
                    st.write(f"- Total primers: {len(df_primer)}")
                    for pid, info in primer_plate_info.items():
                        st.write(f"- {pid}: {len(info['wells'])} wells ({info['type']}, {info['plate_type']})")
                st.markdown("**Transfer Volume Ranges**")
                st.write(
                    f"- Plasmid: {df['Plasmid_transfer_volume_nL'].min():.0f} - {df['Plasmid_transfer_volume_nL'].max():.0f} nL")
                st.write(f"- Primer: {df['uL_primer'].min():.3f} - {df['uL_primer'].max():.3f} µL")
                st.write(
                    f"- Water: {df['Water transfer (nL)'].min():.0f} - {df['Water transfer (nL)'].max():.0f} nL")
                st.markdown("**Plate Types & Liquid Classes**")
                st.write(
                    f"- SourcePlate1: {source_plate1_type} → {PLATE_SPECS[source_plate1_type]['liquid_class']}")
                for pid, info in primer_plate_info.items():
                    ptype = info['plate_type']
                    st.write(f"- {pid}: {ptype} → {PLATE_SPECS[ptype]['liquid_class']}")

        records = []

        # Primer transfers (from dedicated primer plates)
        logger.info("Creating primer transfer records...")
        primer_count = 0
        for _, row in df.iterrows():
            dest = row["Destination well"]
            for col in ["Primer 1", "Primer 2"]:
                primer = row[col]
                if pd.isna(primer):
                    continue
                if primer not in df_primer.index:
                    st.error(f"Primer '{primer}' not in primer file")
                    st.stop()
                src_well = df_primer.at[primer, "Well"]
                plate_id = df_primer.at[primer, "Plate_ID"]
                plate_type = df_primer.at[primer, "Plate_Type"]
                # Get liquid class for this plate type
                liquid_class = PLATE_SPECS[plate_type]['liquid_class']
                # calculate raw transfer volume in nL, then round to nearest 25 nL with minimum 25 nL
                vol_nL = float(row["uL_primer"]) * 1000
                vol_nL = max(25, round(vol_nL / 25) * 25)
                records.append({
                    "Source Well": src_well,
                    "Source Plate Name": f"{project_name}_{plate_id}",
                    "Destination Well": dest,
                    "Transfer Volume": vol_nL,
                    "Molecule": primer,
                    "Transfer_Type": "Primer",
                    "Plate_ID": plate_id,
                    "Plate_Type": plate_type,
                    "Liquid_Class": liquid_class,
                })
                primer_count += 1
        logger.info(f"Created {primer_count} primer transfer records")

        # Get SourcePlate1 specs
        sp1_liquid_class = PLATE_SPECS[source_plate1_type]['liquid_class']

        # Plasmid transfers (Quadrant 1 on SourcePlate1)
        logger.info("Creating plasmid transfer records...")
        plasmid_count = 0
        for _, row in df.iterrows():
            dest = row["Destination well"]
            src96 = row["Plasmid source well 96"]
            src384 = Q1map.get(src96)
            # calculate plasmid transfer volume in nL, rounded to 25 nL increments
            vol_nL = float(row["Plasmid_transfer_volume_nL"])
            vol_nL = max(25, round(vol_nL / 25) * 25)
            records.append({
                "Source Well": src384,
                "Source Well 96": src96,
                "Source Plate Name": f"{project_name}_SourcePlate1",
                "Destination Well": dest,
                "Transfer Volume": vol_nL,
                "Molecule": row["Template_plasmid"],
                "Transfer_Type": "Plasmid",
                "Quadrant": 1,
                "Plate_Type": source_plate1_type,
                "Liquid_Class": sp1_liquid_class,
            })
            plasmid_count += 1
        logger.info(f"Created {plasmid_count} plasmid transfer records")

        # Water transfers (Quadrant 3 on SourcePlate1)
        logger.info("Creating water transfer records...")
        water_count = 0
        for _, row in df.iterrows():
            dest = row["Destination well"]
            src96 = row["Water source well 96"]
            src384 = Q3map.get(src96)
            # calculate water transfer volume in nL, rounded to 25 nL increments
            vol_nL = float(row["Water transfer (nL)"])
            vol_nL = max(25, round(vol_nL / 25) * 25)
            records.append({
                "Source Well": src384,
                "Source Well 96": src96,
                "Source Plate Name": f"{project_name}_SourcePlate1",
                "Destination Well": dest,
                "Transfer Volume": vol_nL,
                "Molecule": "Water",
                "Transfer_Type": "Water",
                "Quadrant": 3,
                "Plate_Type": source_plate1_type,
                "Liquid_Class": sp1_liquid_class,
            })
            water_count += 1
        logger.info(f"Created {water_count} water transfer records")

        #BT_HERE
        # Polymerase transfers (Quadrant 4 on SourcePlate1)
        if add_polyermase:
            logger.info("Creating polymerase transfer records...")
            polymerase_count = 0
            for _, row in df.iterrows():
                dest = row["Destination well"]
                src96 = row["Polymerase source well 96"]
                src384 = Q3map.get(src96)
            # calculate water transfer volume in nL, rounded to 25 nL increments
                vol_nL = float(row["Polymerase transfer (nL)"])
                vol_nL = max(25, round(vol_nL / 25) * 25)
                records.append({
                    "Source Well": src384,
                    "Source Well 96": src96,
                    "Source Plate Name": f"{project_name}_SourcePlate1",
                    "Destination Well": dest,
                    "Transfer Volume": vol_nL,
                    "Molecule": "Polymerase",
                    "Transfer_Type": "Protein",
                    "Quadrant": 4,
                    "Plate_Type": source_plate1_type,
                    "Liquid_Class": sp1_liquid_class,
                })
            water_count += 1
            logger.info(f"Created {polymerase_count} water transfer records")

        # Build DataFrame
        logger.info(f"Building echo_df with {len(records)} total records")
        echo_df = pd.DataFrame(records)
        logger.info(f"echo_df created with shape: {echo_df.shape}")
        logger.info(f"echo_df columns: {echo_df.columns.tolist()}")
        # Ensure molecule names are strings
        echo_df['Molecule'] = echo_df['Molecule'].astype(str)
        # Set destination plate name (same for all transfers)
        echo_df["Destination Plate Name"] = project_name + "_DP96"
        # Dynamic assignment of source wells based on packing logic
        # Override individual transfer source wells to minimize number of source wells
        # accumulate per-quadrant source-well DataFrames for SourcePlate1 (quadrants 1 and 3)
        logger.info("Starting source well packing for quadrants 1 and 3...")
        # Get SourcePlate1 volume parameters
        sp1_dead_vol = PLATE_SPECS[source_plate1_type]['dead_volume_uL']
        sp1_max_vol = PLATE_SPECS[source_plate1_type]['max_volume_uL']
        logger.info(f"  Using {source_plate1_type}: dead={sp1_dead_vol}µL, max={sp1_max_vol}µL")

        source_well_dfs = []
        if add_polyermase:
            for q in [1, 3, 4]:  # Only process plasmid (Q1), water (Q3), and polymerase (Q4) on SourcePlate1
                logger.info(f"Processing quadrant {q}")
                # select transfers for this quadrant - reset index to avoid issues
                df_q = echo_df[echo_df.get("Quadrant") == q][["Molecule", "Transfer Volume"]].reset_index()
                logger.info(f"  Quadrant {q}: {len(df_q)} transfers found")
                if df_q.empty:
                    logger.info(f"  Quadrant {q} is empty, skipping")
                    continue
                # Store original indices
                original_indices = df_q['index'].tolist()
                logger.info(f"  Stored {len(original_indices)} original indices")
                # Drop the index column for calculate_source_wells
                df_q_for_calc = df_q[["Molecule", "Transfer Volume"]].copy()
                logger.info(
                    f"  df_q_for_calc shape: {df_q_for_calc.shape}, dtypes: {df_q_for_calc.dtypes.to_dict()}")
                # calculate how to pack into 96 wells using SourcePlate1 specs
                try:
                    sp_df = calculate_source_wells(df_q_for_calc,
                                                   dead_volume_uL=sp1_dead_vol,
                                                   max_volume_uL=sp1_max_vol)
                    logger.info(f"  Packing complete: {len(sp_df)} source wells needed")
                except Exception as e:
                    logger.error(f"  Error in calculate_source_wells for quadrant {q}: {str(e)}")
                    logger.error(f"  df_q_for_calc head:\n{df_q_for_calc.head()}")
                    raise
                # sort alphabetically by molecule for easy plate loading
                sp_df = sp_df.sort_values('Molecule').reset_index(drop=True)
                # map pack wells to actual well labels
                sp_df["Source Well 96"] = sp_df["Well_id"].apply(lambda i: WELLS96[i])
                Qmap = map_96_to_384_quadrant(q)
                sp_df["Source Well"] = sp_df["Source Well 96"].map(Qmap)
                sp_df["Quadrant"] = q
                logger.info(f"  Mapped to wells, updating echo_df...")
                # assign back to echo_df using the original indices
                for idx, row in sp_df.iterrows():
                    for local_tid in row["Transfer_IDs"]:
                        # Map local index back to original echo_df index
                        actual_tid = original_indices[local_tid]
                        echo_df.at[actual_tid, "Source Well 96"] = row["Source Well 96"]
                        echo_df.at[actual_tid, "Source Well"] = row["Source Well"]
                source_well_dfs.append(sp_df)
                logger.info(f"  Quadrant {q} complete")
            logger.info("Source well packing complete")

        else:
            for q in [1, 3]:  # Only process plasmid (Q1) and water (Q3) on SourcePlate1
                logger.info(f"Processing quadrant {q}")
                # select transfers for this quadrant - reset index to avoid issues
                df_q = echo_df[echo_df.get("Quadrant") == q][["Molecule", "Transfer Volume"]].reset_index()
                logger.info(f"  Quadrant {q}: {len(df_q)} transfers found")
                if df_q.empty:
                    logger.info(f"  Quadrant {q} is empty, skipping")
                    continue
                # Store original indices
                original_indices = df_q['index'].tolist()
                logger.info(f"  Stored {len(original_indices)} original indices")
                # Drop the index column for calculate_source_wells
                df_q_for_calc = df_q[["Molecule", "Transfer Volume"]].copy()
                logger.info(
                    f"  df_q_for_calc shape: {df_q_for_calc.shape}, dtypes: {df_q_for_calc.dtypes.to_dict()}")
                # calculate how to pack into 96 wells using SourcePlate1 specs
                try:
                    sp_df = calculate_source_wells(df_q_for_calc,
                                                   dead_volume_uL=sp1_dead_vol,
                                                   max_volume_uL=sp1_max_vol)
                    logger.info(f"  Packing complete: {len(sp_df)} source wells needed")
                except Exception as e:
                    logger.error(f"  Error in calculate_source_wells for quadrant {q}: {str(e)}")
                    logger.error(f"  df_q_for_calc head:\n{df_q_for_calc.head()}")
                    raise
                # sort alphabetically by molecule for easy plate loading
                sp_df = sp_df.sort_values('Molecule').reset_index(drop=True)
                # map pack wells to actual well labels
                sp_df["Source Well 96"] = sp_df["Well_id"].apply(lambda i: WELLS96[i])
                Qmap = map_96_to_384_quadrant(q)
                sp_df["Source Well"] = sp_df["Source Well 96"].map(Qmap)
                sp_df["Quadrant"] = q
                logger.info(f"  Mapped to wells, updating echo_df...")
                # assign back to echo_df using the original indices
                for idx, row in sp_df.iterrows():
                    for local_tid in row["Transfer_IDs"]:
                        # Map local index back to original echo_df index
                        actual_tid = original_indices[local_tid]
                        echo_df.at[actual_tid, "Source Well 96"] = row["Source Well 96"]
                        echo_df.at[actual_tid, "Source Well"] = row["Source Well"]
                source_well_dfs.append(sp_df)
                logger.info(f"  Quadrant {q} complete")
            logger.info("Source well packing complete")

        # Display and download (sorted by Transfer Volume descending)
        echo_df = echo_df.sort_values("Transfer Volume", ascending=False).reset_index(drop=True)

        # Reorder columns for better Echo CSV format
        column_order = [
            "Source Plate Name", "Source Well", "Destination Plate Name", "Destination Well",
            "Transfer Volume", "Liquid_Class", "Molecule", "Transfer_Type", "Plate_Type"
        ]
        # Add remaining columns that might exist
        remaining_cols = [col for col in echo_df.columns if col not in column_order]
        final_columns = column_order + remaining_cols
        # Only include columns that exist
        final_columns = [col for col in final_columns if col in echo_df.columns]
        echo_df_display = echo_df[final_columns]

        st.subheader("PCR Echo Transfer CSV")
        st.dataframe(echo_df_display)
        csv_data = echo_df_display.to_csv(index=False).encode("utf-8")
        st.download_button(
            "Download PCR Echo CSV",
            data=csv_data,
            file_name=f"{project_name}_PCR_Echo.csv",
            mime="text/csv",
        )
        # Source Plate Setup
        st.subheader("Source Plate Setup")

        # SourcePlate1 - Quadrants 1 (Template) and 3 (Water)
        if add_polyermase:
            st.markdown(f"### {project_name}_SourcePlate1")
            quad_labels = {1: 'Template', 3: 'Water', 4: 'Polymerase'}
            for q in [1, 3, 4]:
                label = quad_labels.get(q)
                st.markdown(f"**Quadrant {q} - {label}**")
                # Get the pre-calculated source well data
                sp_df = next((df for df in source_well_dfs if df['Quadrant'].iloc[0] == q), None)
                if sp_df is None or sp_df.empty:
                    st.write(f"No {label.lower()} transfers in this quadrant.")
                    continue
                # Add 384-well column name if not present
                if 'Source Well 384' not in sp_df.columns:
                    sp_df['Source Well 384'] = sp_df['Source Well']
                # display table and plate map side by side
                col1, col2 = st.columns([1, 1])
                with col1:
                    st.dataframe(
                        sp_df[["Molecule", "Source Well 96", "Source Well 384", "Minimum Volume (nL)"]]
                    )
                with col2:
                    # build dicts for plotting
                    vols = dict(zip(sp_df["Source Well 96"], sp_df["Minimum Volume (nL)"]))
                    names = dict(zip(sp_df["Source Well 96"], sp_df["Molecule"]))
                    # plot with quadrant title
                    fig = plot_96_well_plate(
                        vols,
                        molecule_names=names,
                        title=f"Quadrant {q} - {label}"
                    )
                    st.pyplot(fig)
        else:
            st.markdown(f"### {project_name}_SourcePlate1")
            quad_labels = {1: 'Template', 3: 'Water'}
            for q in [1, 3]:
                label = quad_labels.get(q)
                st.markdown(f"**Quadrant {q} - {label}**")
                # Get the pre-calculated source well data
                sp_df = next((df for df in source_well_dfs if df['Quadrant'].iloc[0] == q), None)
                if sp_df is None or sp_df.empty:
                    st.write(f"No {label.lower()} transfers in this quadrant.")
                    continue
                # Add 384-well column name if not present
                if 'Source Well 384' not in sp_df.columns:
                    sp_df['Source Well 384'] = sp_df['Source Well']
                # display table and plate map side by side
                col1, col2 = st.columns([1, 1])
                with col1:
                    st.dataframe(
                        sp_df[["Molecule", "Source Well 96", "Source Well 384", "Minimum Volume (nL)"]]
                    )
                with col2:
                    # build dicts for plotting
                    vols = dict(zip(sp_df["Source Well 96"], sp_df["Minimum Volume (nL)"]))
                    names = dict(zip(sp_df["Source Well 96"], sp_df["Molecule"]))
                    # plot with quadrant title
                    fig = plot_96_well_plate(
                        vols,
                        molecule_names=names,
                        title=f"Quadrant {q} - {label}"
                    )
                    st.pyplot(fig)

        # Primer Plates - Show each dedicated primer plate
        st.markdown("### Primer Plates")
        primer_plate_dfs = {}
        for plate_id, info in primer_plate_info.items():
            plate_type_str = info['plate_type']
            st.markdown(f"**{project_name}_{plate_id}** ({info['type']}, {plate_type_str})")
            # Get primer transfers for this plate
            df_primers = echo_df[echo_df.get("Plate_ID") == plate_id][
                ["Molecule", "Source Well", "Transfer Volume"]]
            if df_primers.empty:
                st.write(f"No primers on {plate_id}")
                continue

            # Get dead volume for this plate type
            dead_vol_nL = PLATE_SPECS[plate_type_str]['dead_volume_uL'] * 1000

            # Aggregate volumes by well
            primer_vols = df_primers.groupby(['Source Well', 'Molecule'])['Transfer Volume'].sum().reset_index()
            # Add dead volume based on plate type
            primer_vols['Minimum Volume (nL)'] = primer_vols['Transfer Volume'] + dead_vol_nL

            # Store for later use
            primer_plate_dfs[plate_id] = primer_vols

            # Display table and plate map side by side
            col1, col2 = st.columns([1, 1])
            with col1:
                st.dataframe(
                    primer_vols[["Molecule", "Source Well", "Minimum Volume (nL)"]]
                )
            with col2:
                # build dicts for plotting
                vols = dict(zip(primer_vols["Source Well"], primer_vols["Minimum Volume (nL)"]))
                names = dict(zip(primer_vols["Source Well"], primer_vols["Molecule"]))
                # Use appropriate plotting function based on plate type
                if info['type'] == '384w':
                    fig = plot_384_well_plate(vols, names, title=f"{project_name}_{plate_id}")
                else:
                    fig = plot_96_well_plate(vols, names, title=f"{project_name}_{plate_id}")
                st.pyplot(fig)
    except Exception as e:
        logger.error(f"Error generating PCR Echo CSV: {str(e)}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        st.error(f"Error generating PCR Echo CSV: {e}")

        # Show detailed error information in an expander
        with st.expander("Show detailed error information"):
            st.code(traceback.format_exc())
        st.stop()

    # 384-well Source Plate Overviews (one for each plate)
    st.write('##')
    st.subheader("384-Well Source Plate Overviews")

    # SourcePlate1 (contains quadrants 1 and 3)
    if add_polyermase:
        if source_well_dfs:
            st.markdown(f"### {project_name}_SourcePlate1")
            all_sp = pd.concat(source_well_dfs, ignore_index=True)
            if 'Source Well 384' not in all_sp.columns:
                all_sp['Source Well 384'] = all_sp['Source Well']
            vols_384 = dict(zip(all_sp['Source Well 384'], all_sp['Minimum Volume (nL)']))
            names_384 = dict(zip(all_sp['Source Well 384'], all_sp['Molecule']))
            fig_sp1 = plot_384_well_plate(
                vols_384, names_384, max_width=12,
                title=f"{project_name}_SourcePlate1 (Template + Water)"
            )
            st.pyplot(fig_sp1)
        else:
            st.write("No source wells for SourcePlate1.")
    else:
        if source_well_dfs:
            st.markdown(f"### {project_name}_SourcePlate1")
            all_sp = pd.concat(source_well_dfs, ignore_index=True)
            if 'Source Well 384' not in all_sp.columns:
                all_sp['Source Well 384'] = all_sp['Source Well']
            vols_384 = dict(zip(all_sp['Source Well 384'], all_sp['Minimum Volume (nL)']))
            names_384 = dict(zip(all_sp['Source Well 384'], all_sp['Molecule']))
            fig_sp1 = plot_384_well_plate(
                vols_384, names_384, max_width=12,
                title=f"{project_name}_SourcePlate1 (Template + Water)"
            )
            st.pyplot(fig_sp1)
        else:
            st.write("No source wells for SourcePlate1.")

    # Primer Plates (show 384w plates only in overview)
    for plate_id, info in primer_plate_info.items():
        if info['type'] == '384w' and plate_id in primer_plate_dfs:
            st.markdown(f"### {project_name}_{plate_id}")
            primer_df = primer_plate_dfs[plate_id]
            vols_primer = dict(zip(primer_df['Source Well'], primer_df['Minimum Volume (nL)']))
            names_primer = dict(zip(primer_df['Source Well'], primer_df['Molecule']))
            fig_primer = plot_384_well_plate(
                vols_primer, names_primer, max_width=12,
                title=f"{project_name}_{plate_id} (Primers)"
            )
            st.pyplot(fig_primer)

    # Destination Plate Map (96-well)
    st.write('##')
    st.subheader("Destination Plate Map")
    # use original template df for mapping
    dest_map = dict(
        zip(df['Destination well'], df['Fragment_name'].astype(str))
    )
    fig_dp = plot_96_destination_plate(dest_map, max_width=12, title="Destination Plate")
    st.pyplot(fig_dp)
    # ── Write all Echo outputs to working_dir (same folder as DIMPLE outputs) ──
    st.write('##')
    st.subheader("Download All Results (ZIP)")

    out = pathlib.Path(working_dir)

    def save(filename: str, data: bytes):
        """Write bytes to working_dir and return the data unchanged."""
        (out / filename).write_bytes(data)
        return data

    # Echo transfer CSV
    save(f"{project_name}_PCR_Echo.csv",
         echo_df_display.to_csv(index=False).encode())

    # SourcePlate1 — quadrant CSVs and images
    if add_polyermase:
        quad_labels = {1: 'Template', 3: 'Water', 4: 'Polymerase'}
    else:
        quad_labels = {1: 'Template', 3: 'Water'}
    for sp_df in source_well_dfs:
        if sp_df.empty:
            continue
        q = sp_df['Quadrant'].iloc[0]
        name = quad_labels.get(q, f"Quadrant{q}")
        if 'Source Well 384' not in sp_df.columns:
            sp_df['Source Well 384'] = sp_df['Source Well']
        save(f"SourcePlate1_Quadrant_{q}_{name}.csv",
             sp_df[['Source Well 96', 'Source Well 384', 'Molecule', 'Minimum Volume (nL)']]
             .to_csv(index=False).encode())
        vols_q  = dict(zip(sp_df['Source Well 96'], sp_df['Minimum Volume (nL)']))
        names_q = dict(zip(sp_df['Source Well 96'], sp_df['Molecule']))
        fig_q   = plot_96_well_plate(vols_q, names_q,
                                     title=f"SourcePlate1 - Quadrant {q} ({name})")
        buf_q = io.BytesIO()
        fig_q.savefig(buf_q, format='png')
        save(f"SourcePlate1_Quadrant_{q}_{name}.png", buf_q.getvalue())

    # SourcePlate1 — 384-well overview CSV and image
    if source_well_dfs:
        all_sp = pd.concat(source_well_dfs, ignore_index=True)
        if 'Source Well 384' not in all_sp.columns:
            all_sp['Source Well 384'] = all_sp['Source Well']
        df_384 = all_sp[['Source Well 96', 'Source Well 384', 'Molecule', 'Minimum Volume (nL)']].copy()
        save(f"{project_name}_SourcePlate1_384w.csv", df_384.to_csv(index=False).encode())
        vols_384  = dict(zip(all_sp['Source Well 384'], all_sp['Minimum Volume (nL)']))
        names_384 = dict(zip(all_sp['Source Well 384'], all_sp['Molecule']))
        fig_384   = plot_384_well_plate(vols_384, names_384,
                                        title=f"{project_name}_SourcePlate1 (Template + Water)")
        buf_384 = io.BytesIO()
        fig_384.savefig(buf_384, format='png')
        save(f"{project_name}_SourcePlate1_384w.png", buf_384.getvalue())

    # Primer plates — CSV and image per plate
    for plate_id, info in primer_plate_info.items():
        if plate_id not in primer_plate_dfs:
            continue
        primer_df = primer_plate_dfs[plate_id]
        csv_name  = f"{project_name}_{plate_id}_{info['type']}.csv"
        save(csv_name, primer_df[['Source Well', 'Molecule', 'Minimum Volume (nL)']].to_csv(index=False).encode())
        vols_primer  = dict(zip(primer_df['Source Well'], primer_df['Minimum Volume (nL)']))
        names_primer = dict(zip(primer_df['Source Well'], primer_df['Molecule']))
        fig_primer   = (
            plot_384_well_plate(vols_primer, names_primer,
                                title=f"{project_name}_{plate_id} (Primers)")
            if info['type'] == '384w'
            else plot_96_well_plate(vols_primer, names_primer,
                                    title=f"{project_name}_{plate_id} (Primers)")
        )
        buf_primer = io.BytesIO()
        fig_primer.savefig(buf_primer, format='png')
        save(f"{project_name}_{plate_id}_{info['type']}.png", buf_primer.getvalue())

    # Destination plate — CSV and image
    df_dest = pd.DataFrame({'Destination well': list(dest_map.keys()),
                            'Fragment_name':    list(dest_map.values())})
    save(f"{project_name}_destination.csv", df_dest.to_csv(index=False).encode())
    buf_dest = io.BytesIO()
    fig_dp.savefig(buf_dest, format='png')
    save(f"{project_name}_destination.png", buf_dest.getvalue())

    # ── ZIP entire working_dir (DIMPLE + Echo files together) ────────────────
    zip_buffer = io.BytesIO()
    with zipfile.ZipFile(zip_buffer, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in sorted(out.iterdir()):
            if f.is_file():
                zf.write(f, arcname=f.name)
    # ZipFile finalises (writes central directory) when the with block closes
    zip_buffer.seek(0)
    st.download_button(
        label="⬇ Download All Results (ZIP)",
        data=zip_buffer.getvalue(),
        file_name=f"{project_name}_all_results.zip",
        mime="application/zip",
    )
    uploaded_file = 'gg_template.xlsx'
    status_box.empty()
    _msg = f"✅ DIMPLE completed! Output files written to: `{working_dir}`"
    st.session_state.run_status = "ok"
    st.session_state.run_message = _msg
    st.success(_msg)
    st.caption("Full output log is printed in the terminal where you launched Streamlit.")
except Exception as _exc:
    status_box.empty()
    _msg = f"{type(_exc).__name__}: {_exc}"
    st.session_state.run_status  = "error"
    st.session_state.run_message = f"DIMPLE encountered an error: {_msg}"
    st.error(f"DIMPLE encountered an error:\n\n`{_msg}`")
    st.caption("Check the terminal window for the full traceback.")
# Generate button

#finally:
 #   try:
  #      os.unlink(gene_file_path)
   # except OSError:
    #    pass

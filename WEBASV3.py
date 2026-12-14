"""ND5 Phylogenetic Explorer — V15.

Compares the mitochondrial ND5 gene across species pulled from NCBI:
a pairwise similarity matrix, a pairwise detail view, a neighbour-joining
tree, and the raw sequences as FASTA.

V15 changes (cleanup of V14):
- Removed dead code (unused helpers and a never-triggered "pending accession" block).
- Results are stored by species key, so switching language after fetching
  re-labels everything instead of keeping the old language.
- FASTA download now has proper line breaks between records.
- Advanced accession accepts GenBank accessions (e.g. MN123456.1), not only RefSeq.
- Pairwise identity is cached, so re-fetching the same species is fast.
- All UI text lives in LANGS (no more inline `if language == "English"`).
- New layout: numbered steps, stat cards, Similarity / Tree / Sequences tabs,
  colour legend, GC content table, clear-selection button, feedback in sidebar.
"""

import html
import os
import re
import time
from copy import deepcopy
from io import BytesIO
from urllib.error import HTTPError, URLError

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st
from Bio import Entrez, Phylo, SeqIO
from Bio.Align import PairwiseAligner
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from matplotlib import font_manager, rcParams
from matplotlib.collections import LineCollection

# =====================================================================
# FONT (Thai support in matplotlib)
# =====================================================================
FONT_PATH = os.path.abspath("fonts/NotoSansThai-Regular.ttf")
if not os.path.exists(FONT_PATH):
    raise FileNotFoundError(f"Font not found: {FONT_PATH}")

font_manager.fontManager.addfont(FONT_PATH)
font_prop = font_manager.FontProperties(fname=FONT_PATH)
rcParams["font.family"] = font_prop.get_name()
rcParams["axes.unicode_minus"] = False
plt.rcParams["toolbar"] = "None"

# =====================================================================
# PAGE CONFIG + THEME
# =====================================================================
st.set_page_config(
    page_title="ตัวสำรวจสายวิวัฒนาการ ND5",
    page_icon="🧬",
    layout="centered",
    initial_sidebar_state="expanded",
)

COLORS = {
    "BG": "#0b1120",
    "SURFACE": "#111827",
    "SURFACE_2": "#1f2937",
    "BORDER": "#2b3646",
    "TEXT": "#e5e7eb",
    "MUTED": "#9ca3af",
    "ACCENT": "#22c55e",
    "ACCENT_STRONG": "#16a34a",
    "BRANCH": "#cbd5e1",
}
C = COLORS

st.markdown(f"""
<style>
:root {{
    --bg: {C['BG']};
    --surface: {C['SURFACE']};
    --surface-2: {C['SURFACE_2']};
    --border: {C['BORDER']};
    --text: {C['TEXT']};
    --muted: {C['MUTED']};
    --accent: {C['ACCENT']};
    --accent-strong: {C['ACCENT_STRONG']};
}}

/* ---------- base ---------- */
.stApp, header[data-testid="stHeader"] {{ background: var(--bg) !important; }}
html, body, div, span, p, label, li, h1, h2, h3, h4, h5, h6 {{ color: var(--text) !important; }}
section[data-testid="stSidebar"] > div {{ background: var(--surface) !important; border-right: 1px solid var(--border); }}
h1, h2, h3 {{ letter-spacing: -0.4px !important; font-weight: 600 !important; }}
[data-testid="stCaptionContainer"], [data-testid="stCaptionContainer"] * {{ color: var(--muted) !important; }}
a, a * {{ color: var(--accent) !important; }}

/* ---------- buttons ---------- */
.stButton button, .stDownloadButton button, .stFormSubmitButton button, .stLinkButton a {{
    border-radius: 10px !important;
    padding: 0.5rem 1.1rem !important;
    width: 100% !important;
    font-weight: 600 !important;
    transition: filter .15s ease, transform .05s ease;
}}
button[data-testid^="stBaseButton-primary"], .stDownloadButton button {{
    background: var(--accent-strong) !important;
    border: 1px solid var(--accent-strong) !important;
}}
button[data-testid^="stBaseButton-primary"] *, .stDownloadButton button * {{ color: #fff !important; }}
button[data-testid^="stBaseButton-secondary"], .stLinkButton a {{
    background: transparent !important;
    border: 1px solid var(--border) !important;
}}
button:hover {{ filter: brightness(1.12); }}
button:active {{ transform: translateY(1px); }}

/* ---------- inputs ---------- */
div[data-baseweb="select"] > div, div[data-baseweb="input"] > div, div[data-baseweb="base-input"], input, textarea {{
    background: var(--surface) !important;
    border-color: var(--border) !important;
    color: var(--text) !important;
}}
ul[role="listbox"], li[role="option"] {{ background: var(--surface-2) !important; }}
div[data-baseweb="select"] svg, [data-testid="stExpander"] summary svg {{ fill: var(--text) !important; }}

/* ---------- expanders / forms ---------- */
[data-testid="stExpander"] details {{
    background: var(--surface) !important;
    border: 1px solid var(--border) !important;
    border-radius: 12px !important;
}}
[data-testid="stForm"] {{ border: 1px solid var(--border) !important; border-radius: 14px !important; background: rgba(17,24,39,.55); }}

/* ---------- tabs ---------- */
[data-baseweb="tab-list"] {{ gap: 4px; border-bottom: 1px solid var(--border); }}
[data-baseweb="tab"] {{ padding: 8px 14px !important; border-radius: 10px 10px 0 0; }}
[data-baseweb="tab"][aria-selected="true"] p {{ color: var(--accent) !important; font-weight: 600 !important; }}
[data-baseweb="tab-highlight"] {{ background: var(--accent) !important; }}

/* ---------- progress ---------- */
[data-testid="stProgress"] div[role="progressbar"] > div > div > div {{ background: var(--accent) !important; }}

/* ---------- code ---------- */
pre, code {{ background: #070b14 !important; color: #d1d7e0 !important; border-radius: 10px !important; }}

/* ---------- custom components ---------- */
@keyframes nd5-rise {{ from {{ opacity: 0; transform: translateY(10px); }} to {{ opacity: 1; transform: none; }} }}
@keyframes nd5-pulse {{ 0%, 100% {{ opacity: .35; }} 50% {{ opacity: 1; }} }}
@keyframes nd5-drift {{ from {{ transform: translateX(0); }} to {{ transform: translateX(-60px); }} }}
@keyframes nd5-fill {{ from {{ width: 8px; }} to {{ width: 104px; }} }}
@keyframes nd5-shine {{ to {{ background-position: 200% center; }} }}

/* hero */
.stApp .nd5-hero {{ position: relative; overflow: hidden; border-radius: 20px; margin: 0.5rem 0 1.5rem;
    padding: 1.6rem 1.5rem 1.3rem; border: 1px solid var(--border);
    background: radial-gradient(120% 140% at 100% 0%, rgba(14,165,233,.22) 0%, transparent 55%),
                radial-gradient(90% 120% at 0% 100%, rgba(34,197,94,.20) 0%, transparent 60%), var(--surface);
    animation: nd5-rise .5s ease both; }}
.stApp .nd5-hero-content {{ position: relative; z-index: 1; max-width: 72%; }}
.stApp .nd5-kicker {{ font-size: 12px; font-weight: 700; letter-spacing: .12em; text-transform: uppercase; color: var(--accent) !important; }}
.stApp .nd5-title {{ font-size: 1.7rem; font-weight: 800; line-height: 1.25; letter-spacing: -0.5px; margin-top: 4px;
    background: linear-gradient(90deg, #f0fdf4, #86efac, #7dd3fc, #f0fdf4); background-size: 200% auto;
    -webkit-background-clip: text; background-clip: text; -webkit-text-fill-color: transparent;
    animation: nd5-shine 8s linear infinite; }}
.stApp .nd5-sub {{ color: var(--muted) !important; font-size: 0.92rem; margin: 0.6rem 0 0; line-height: 1.6; }}
.stApp .nd5-pills {{ display: flex; flex-wrap: wrap; gap: 6px; margin-top: 0.9rem; }}
.stApp .nd5-pill {{ font-size: 12px; padding: 4px 11px; border-radius: 999px; backdrop-filter: blur(4px);
    border: 1px solid rgba(148,163,184,.25); background: rgba(15,23,42,.55); color: #cbd5e1 !important; }}
.stApp .nd5-helix {{ position: absolute; right: -10px; top: 50%; transform: translateY(-50%); width: 34%; max-width: 230px; opacity: .9; }}
.stApp .nd5-helix-track {{ animation: nd5-drift 6s linear infinite; }}
.stApp .nd5-helix .rung {{ animation: nd5-pulse 2.4s ease-in-out infinite; }}

/* how to use */
.stApp .nd5-howto-title {{ display: flex; align-items: center; gap: 8px; font-size: 1.05rem; font-weight: 700; margin: 0 0 0.6rem; }}
.stApp .nd5-steps {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr)); gap: 12px; margin-bottom: 1.75rem; }}
.stApp .nd5-step {{ background: var(--surface); border: 1px solid var(--border); border-radius: 16px; overflow: hidden;
    transition: transform .2s ease, border-color .2s ease, box-shadow .2s ease; animation: nd5-rise .5s ease both; }}
.stApp .nd5-step:nth-child(2) {{ animation-delay: .08s; }}
.stApp .nd5-step:nth-child(3) {{ animation-delay: .16s; }}
.stApp .nd5-step:nth-child(4) {{ animation-delay: .24s; }}
.stApp .nd5-step:hover {{ transform: translateY(-4px); border-color: rgba(34,197,94,.6); box-shadow: 0 10px 28px rgba(0,0,0,.35); }}
.stApp .nd5-step-art {{ background: linear-gradient(180deg, #0f1a2e, #0b1322); border-bottom: 1px solid var(--border); padding: 10px; }}
.stApp .nd5-step-art svg {{ display: block; width: 100%; height: auto; }}
.stApp .nd5-step-body {{ padding: 10px 12px 12px; }}
.stApp .nd5-step-num {{ display: inline-flex; width: 22px; height: 22px; border-radius: 50%;
    align-items: center; justify-content: center; font-size: 12px; font-weight: 800;
    background: var(--accent-strong); color: #fff !important; margin-right: 6px; }}
.stApp .nd5-step-optional {{ background: #475569; }}
.stApp .nd5-step-text {{ font-size: 0.86rem; line-height: 1.45; display: inline; }}
.stApp .nd5-fill-bar {{ animation: nd5-fill 2.2s ease-in-out infinite alternate; }}

/* section headers */
.stApp .nd5-section {{ display: flex; align-items: center; gap: 12px; margin: 2rem 0 0.4rem; }}
.stApp .nd5-section-icon {{ width: 38px; height: 38px; border-radius: 12px; display: flex; align-items: center; justify-content: center;
    font-size: 18px; background: linear-gradient(135deg, rgba(34,197,94,.25), rgba(14,165,233,.25)); border: 1px solid var(--border); }}
.stApp .nd5-section-num {{ display: block; font-size: 11px; font-weight: 700; color: var(--accent) !important;
    letter-spacing: .1em; text-transform: uppercase; }}
.stApp .nd5-section-title {{ display: block; font-size: 1.2rem; font-weight: 700; line-height: 1.2; }}

/* stats */
.stApp .nd5-stats {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 10px; margin: 0.5rem 0 0.75rem; }}
.stApp .nd5-stat {{ position: relative; overflow: hidden; background: var(--surface); border: 1px solid var(--border);
    border-radius: 16px; padding: 14px 16px; animation: nd5-rise .45s ease both; }}
.stApp .nd5-stat::before {{ content: ""; position: absolute; inset: 0 0 auto 0; height: 3px;
    background: linear-gradient(90deg, #22c55e, #0ea5e9); }}
.stApp .nd5-stat-icon {{ float: right; font-size: 20px; opacity: .85; }}
.stApp .nd5-stat-label {{ font-size: 11px; text-transform: uppercase; letter-spacing: .06em; color: var(--muted) !important; }}
.stApp .nd5-stat-value {{ font-size: 1.5rem; font-weight: 800; margin-top: 4px; }}
@media (max-width: 640px) {{
    .stApp .nd5-hero-content {{ max-width: 100%; }}
    .stApp .nd5-helix {{ opacity: .18; width: 70%; }}
}}
.stApp .nd5-closest {{ font-size: 0.88rem; color: var(--muted) !important; margin-bottom: 0.75rem; }}
.stApp .nd5-closest b {{ color: var(--text) !important; }}

.stApp .nd5-pair {{ background: var(--surface); border: 1px solid var(--border); border-radius: 14px; padding: 16px 20px; margin: 8px 0; }}
.stApp .nd5-pair-names {{ font-size: 13px; color: var(--muted) !important; }}
.stApp .nd5-pair-score {{ font-size: 2.1rem; font-weight: 700; margin: 2px 0 8px; }}
.stApp .nd5-badge {{ display: inline-block; border-radius: 999px; padding: 3px 12px; font-size: 13px; font-weight: 600; }}
.stApp .nd5-pair-desc {{ font-size: 0.88rem; color: var(--muted) !important; margin-top: 8px; }}

.stApp .nd5-legend {{ display: flex; flex-wrap: wrap; gap: 6px; align-items: center; margin: 4px 0 12px; font-size: 12px; }}
.stApp .nd5-legend-item {{ display: inline-flex; align-items: center; gap: 5px; color: var(--muted) !important; }}
.stApp .nd5-swatch {{ width: 14px; height: 14px; border-radius: 4px; display: inline-block; }}

/* similarity: list view */
.stApp .nd5-rank {{ display: grid; gap: 8px; margin: 4px 0 12px; }}
.stApp .nd5-rank-row {{ background: var(--surface); border: 1px solid var(--border); border-radius: 12px; padding: 10px 12px; }}
.stApp .nd5-rank-top {{ display: flex; justify-content: space-between; align-items: center; gap: 10px; }}
.stApp .nd5-rank-name {{ font-size: 1rem; font-weight: 600; line-height: 1.35; }}
.stApp .nd5-rank-num {{ display: inline-flex; min-width: 22px; height: 22px; border-radius: 7px; margin-right: 8px;
    align-items: center; justify-content: center; font-size: 12px; font-weight: 700; background: var(--surface-2); color: var(--muted) !important; }}
.stApp .nd5-rank-score {{ font-size: 1.15rem; font-weight: 800; white-space: nowrap; font-variant-numeric: tabular-nums; }}
.stApp .nd5-rank-track {{ height: 8px; border-radius: 99px; background: var(--surface-2); margin-top: 8px; overflow: hidden; }}
.stApp .nd5-rank-bar {{ height: 100%; border-radius: 99px; }}

/* similarity: table view (scrolls sideways, names stay pinned) */
.stApp .nd5-hm-wrap {{ overflow-x: auto; -webkit-overflow-scrolling: touch; border: 1px solid var(--border);
    border-radius: 12px; margin: 4px 0 12px; max-height: 75vh; }}
.stApp .nd5-hm {{ border-collapse: separate; border-spacing: 2px; font-size: 13px; background: var(--surface); }}
.stApp .nd5-hm thead th {{ position: sticky; top: 0; z-index: 2; background: var(--surface); color: var(--muted) !important;
    font-size: 12px; font-weight: 700; padding: 6px 0; text-align: center; }}
.stApp .nd5-hm td {{ min-width: 46px; height: 36px; text-align: center; border-radius: 6px; font-weight: 600;
    font-variant-numeric: tabular-nums; padding: 0 4px; }}
.stApp .nd5-hm th.nd5-hm-name {{ position: sticky; left: 0; z-index: 1; background: var(--surface); text-align: left;
    white-space: nowrap; padding: 0 10px 0 6px; font-size: 13px; font-weight: 600; color: var(--text) !important; }}
.stApp .nd5-hm thead th.nd5-hm-name {{ z-index: 3; }}
.stApp .nd5-hm-idx {{ color: var(--accent); margin-right: 6px; font-size: 11px; }}
@media (max-width: 640px) {{
    .stApp .nd5-hm th.nd5-hm-name {{ min-width: 118px; max-width: 150px; white-space: normal; font-size: 12.5px; line-height: 1.3; }}
}}

.stApp .nd5-table {{ width: 100%; border-collapse: collapse; font-size: 0.88rem; margin: 6px 0 14px; }}
.stApp .nd5-table th {{ text-align: left; font-size: 11px; text-transform: uppercase; letter-spacing: .05em;
    color: var(--muted) !important; border-bottom: 1px solid var(--border); padding: 8px 6px; }}
.stApp .nd5-table td {{ border-bottom: 1px solid var(--border); padding: 8px 6px; }}
.stApp .nd5-table td.num {{ text-align: right; font-variant-numeric: tabular-nums; }}

.stApp .nd5-footer {{ margin-top: 2.5rem; padding-top: 1rem; border-top: 1px solid var(--border);
    font-size: 12px; color: var(--muted) !important; text-align: center; }}
</style>
""", unsafe_allow_html=True)

# =====================================================================
# NCBI CONFIG
# =====================================================================
Entrez.email = "poonthakorn@gmail.com"
NCBI_ERRORS = (HTTPError, URLError, OSError, ValueError, RuntimeError)
THAI_CHARS = re.compile(r"[฀-๿]")
TRAILING_PARENS = re.compile(r"\s*\(([^()]*)\)\s*$")
FEEDBACK_URL = "https://docs.google.com/forms/d/e/1FAIpQLSfO4ySu4_FiHhOjXz4w87gPZYcfBNikQpo8IeAqBrN9fH8QfA/viewform?usp=dialog"

ND5_FEATURE_TYPES = ("CDS", "gene", "misc_feature", "region", "exon", "mat_peptide")
ND5_GENE_ALIASES = {
    "nd5", "nad5", "mt-nd5", "mtnd5", "nadh5",
    "nadh dehydrogenase subunit 5", "nad dehydrogenase subunit 5", "nad5 gene",
}

# =====================================================================
# BUILT-IN SPECIES
# =====================================================================
BUILTIN_SPECIES = {
    # === Hominins ===
    "Human (Homo sapiens)": "NC_012920.1",
    "Neanderthal (Homo neanderthalensis)": "NC_011137.1",
    "Denisovan (Homo sp. Denisova)": "NC_013993.1",
    # === Great apes ===
    "Chimpanzee (Pan troglodytes)": "NC_001643.1",
    "Bonobo (Pan paniscus)": "NC_001644.1",
    "Western Gorilla (Gorilla gorilla)": "NC_011120.1",
    "Eastern Gorilla (Gorilla beringei)": "NC_037853.1",
    "Bornean Orangutan (Pongo pygmaeus)": "NC_001646.1",
    "Sumatran Orangutan (Pongo abelii)": "NC_002083.1",
    # === Lesser apes ===
    "Common Gibbon (Hylobates lar)": "NC_002082.1",
    # === Old World monkeys ===
    "Rhesus Macaque (Macaca mulatta)": "NC_005943.1",
    "Barbary Macaque (Macaca sylvanus)": "NC_002764.1",
    "Black-and-White Colobus Monkeys (Colobus guereza)": "NC_006901.1",
    "Green Monkey (Chlorocebus sabaeus)": "NC_008066.1",
    "Proboscis Monkey (Nasalis larvatus)": "NC_008216.1",
}

# (icon, English label, Thai label, members by short English name)
CATEGORIES = [
    ("🧑", "Hominins", "กลุ่มมนุษย์", ["Human", "Neanderthal", "Denisovan"]),
    ("🐵", "Closest relatives to human", "ลิงสายพันธุ์ที่ใกล้ชิดกับมนุษย์มากที่สุด", ["Chimpanzee", "Bonobo"]),
    ("🦍", "Great apes", "ลิงไม่มีหางกลุ่มใหญ่", ["Eastern Gorilla", "Western Gorilla"]),
    ("🦧", "Orangutans", "อุรังอุตัง", ["Bornean Orangutan", "Sumatran Orangutan"]),
    ("🌳", "Lesser apes", "ลิงไม่มีหางกลุ่มเล็ก", ["Common Gibbon"]),
    ("🐒", "Old World monkeys", "ลิงโลกเก่า", [
        "Rhesus Macaque", "Barbary Macaque", "Green Monkey",
        "Proboscis Monkey", "Black-and-White Colobus Monkeys",
    ]),
]

# Only these genera go into the main phylogenetic tree.
PRIMATE_TAXON_PREFIXES = (
    "homo", "pan", "gorilla", "pongo", "hylobates",
    "macaca", "chlorocebus", "nasalis", "colobus",
)

# Common-name fallbacks when NCBI has none.
GENUS_COMMON_NAMES = {
    "papio": "Baboon", "macaca": "Macaque", "mandrillus": "Mandrill",
    "theropithecus": "Gelada", "cercocebus": "Mangabey", "lophocebus": "Mangabey",
    "rungwecebus": "Mangabey", "cercopithecus": "Guenon", "chlorocebus": "Vervet monkey",
    "colobus": "Colobus monkey", "piliocolobus": "Red colobus", "trachypithecus": "Langur",
    "presbytis": "Leaf monkey", "semnopithecus": "Langur", "pygathrix": "Douc langur",
    "rhinopithecus": "Snub-nosed monkey", "hylobates": "Gibbon", "nomascus": "Crested gibbon",
    "cebus": "Capuchin", "sapajus": "Capuchin", "saimiri": "Squirrel monkey",
    "alouatta": "Howler monkey", "ateles": "Spider monkey", "callithrix": "Marmoset",
    "saguinus": "Tamarin", "aotus": "Owl monkey", "polyprion": "Wreckfish",
    "acanthistius": "Wirrah", "liparis": "Snailfish", "careproctus": "Snailfish",
    "oreochromis": "Tilapia", "coptodon": "Tilapia", "astatotilapia": "Cichlid",
    "oncorhynchus": "Pacific salmon", "squalidus": "Gudgeon",
}
SPECIES_COMMON_OVERRIDES = {
    "polyprion oxygeneios": "Hapuku",
    "polyprion americanus": "Wreckfish",
    "acanthistius patachonicus": "Patagonian grouper",
    "acanthistius pardalotus": "Leopard wirrah",
}

# =====================================================================
# THAI SPECIES NAMES
# =====================================================================
SPECIES_TH = {
    # --- built-in primates ---
    "Human": "มนุษย์",
    "Neanderthal": "มนุษย์นีแอนเดอร์ธัล",
    "Denisovan": "มนุษย์เดนิโซวาน",
    "Chimpanzee": "ลิงชิมแปนซี",
    "Bonobo": "ลิงโบโนโบ",
    "Eastern Gorilla": "ลิงกอริลลาตะวันออก",
    "Western Gorilla": "ลิงกอริลลาตะวันตก",
    "Bornean Orangutan": "ลิงอุรังอุตังบอร์เนียว",
    "Sumatran Orangutan": "ลิงอุรังอุตังสุมาตรา",
    "Common Gibbon": "ชะนี",
    "Rhesus Macaque": "ลิงวอก",
    "Barbary Macaque": "ลิงบาร์บารี",
    "Green Monkey": "ลิงเขียว",
    "Proboscis Monkey": "ลิงจมูกยาว",
    "Black-and-White Colobus Monkeys": "ลิงโคโลบัสขาวดำ",
    # --- extra primates ---
    "Monkey": "ลิง",
    "Baboon": "ลิงบาบูน",
    "Doguera baboon": "ลิงบาบูนโดเกรา",
    "Gray-shanked douc": "ค่างห้าสีขาเทา",
    "Arunachal macaque": "ลิงมาแคคอรุณาจัล",
    "Indochinese lutung": "ค่างลูตุงอินโดจีน",
    "Highland mangabey": "ลิงแมงกาเบย์ที่ราบสูง",
    "Mandrill": "แมนดริล",
    "Drill": "ดริล",
    "Olive Baboon": "ลิงบาบูนมะกอก",
    "Hamadryas Baboon": "ลิงบาบูนฮามาดริอัส",
    "Gelada": "เจลาดา",
    "Sooty Mangabey": "ลิงแมงกาเบย์ดำ",
    "Patas Monkey": "ลิงพาทาส",
    "Vervet Monkey": "ลิงเวอร์เวต",
    "Diana Monkey": "ลิงไดอานา",
    "Red Colobus": "ลิงโคโลบัสแดง",
    "Crab-eating Macaque": "ลิงแสม",
    "Pig-tailed Macaque": "ลิงกัง",
    "Stump-tailed Macaque": "ลิงเสน",
    "Japanese Macaque": "ลิงมาแคคญี่ปุ่น",
    "Golden Snub-nosed Monkey": "ลิงจมูกเชิดสีทอง",
    "Douc Langur": "ค่างห้าสี",
    "Dusky Leaf Monkey": "ค่างแว่น",
    "White-handed Gibbon": "ชะนีมือขาว",
    "Capuchin": "ลิงคาปูชิน",
    "Squirrel Monkey": "ลิงกระรอก",
    "Howler Monkey": "ลิงฮาวเลอร์",
    "Spider Monkey": "ลิงแมงมุม",
    "Woolly Monkey": "ลิงวูลลี",
    "Owl Monkey": "ลิงนกฮูก",
    "Titi Monkey": "ลิงติติ",
    "Common Marmoset": "ลิงมาร์โมเซ็ต",
    "Cotton-top Tamarin": "ลิงทามารินหัวขาว",
    "Golden Lion Tamarin": "ลิงทามารินสิงโตทอง",
    "Ring-tailed Lemur": "ลีเมอร์หางวง",
    "Slow Loris": "ลิงลม",
    "Tarsier": "ตาร์เซียร์",
    # --- fish ---
    "Gudgeon": "ปลากัด",
    "Cichlid": "ปลาหมอสี",
    "Hapuku": "ปลาฮาปูกุ",
    "Wreckfish": "ปลาสโตนเบส",
    "Patagonian grouper": "ปลากรูเปอร์ปาตาโกเนีย",
    "Leopard wirrah": "ปลาเวอร์ราห์ลายเสือ",
    "Nile tilapia": "ปลานิล",
    "Tilapia": "ปลาหมอเทศ",
    "Redbreast tilapia": "ปลานิลอกแดง",
    "Rufigi tilapia": "ปลานิลรูฟิจิ",
    "Cherry salmon": "ปลาแซลมอนเชอร์รี",
    "Salmon": "ปลาแซลมอน",
    "Western wirrah": "ปลาเวอร์ราห์ตะวันตก",
    "Eastern wirrah": "ปลาเวอร์ราห์ตะวันออก",
    "Wirrah": "ปลาเวอร์ราห์",
    "Peruvian seabass": "ปลาซีแบสเปรู",
    "Scalyjaw koester": "ปลาโคสเตอร์ขากรรไกรเกล็ด",
    "Yellowbanded perch": "ปลาเพิร์ชแถบเหลือง",
    "Sea tadpole": "ปลาลูกอ๊อดทะเล",
    "Striped seasnail": "ปลาหอยทากทะเลลาย",
    "Variegated snailfish": "ปลาหอยทากลายด่าง",
    "Gelatinous snailfish": "ปลาหอยทากวุ้น",
    "Snailfish": "ปลาหอยทาก",
    "Fish": "ปลา",
    "Bluefin tuna": "ปลาทูน่าครีบน้ำเงิน",
    "Yellowfin tuna": "ปลาทูน่าครีบเหลือง",
    "Tuna": "ปลาทูน่า",
    "Catfish": "ปลาดุก",
    "Atlantic salmon": "ปลาแซลมอนแอตแลนติก",
    "Carp": "ปลาคาร์ป",
    "Clownfish": "ปลาการ์ตูน",
    "Sea horse": "ม้าน้ำ",
    "Shark": "ฉลาม",
    "White shark": "ฉลามขาว",
    "Whale shark": "ฉลามวาฬ",
    "Hammerhead shark": "ฉลามหัวค้อน",
    "Tiger shark": "ฉลามเสือ",
    # --- marine mammals ---
    "Blue whale": "วาฬสีน้ำเงิน",
    "Whale": "วาฬ",
    "Humpback whale": "วาฬหลังค่อม",
    "Sperm whale": "วาฬหัวทุย",
    "Fin whale": "วาฬฟิน",
    "Orca": "วาฬเพชฌฆาต",
    "Beluga whale": "วาฬเบลูก้า",
    "Bottlenose dolphin": "โลมาปากขวด",
    "Sea lion": "สิงโตทะเล",
    "Walrus": "วอลรัส",
    "Harbor seal": "แมวน้ำท่าเรือ",
    "Sea otter": "นากทะเล",
    # --- land mammals ---
    "Dog": "สุนัข",
    "Cat": "แมว",
    "Horse": "ม้า",
    "Pig": "หมู",
    "Cow": "วัว",
    "Tiger": "เสือ",
    "Amoy tiger": "เสือโคร่งจีนใต้",
    "Gray wolf": "หมาป่าสีเทา",
    "Red fox": "สุนัขจิ้งจอกแดง",
    "Arctic fox": "สุนัขจิ้งจอกอาร์กติก",
    "Wild boar": "หมูป่า",
    "Goat": "แพะ",
    "Sheep": "แกะ",
    "Donkey": "ลา",
    "Rabbit": "กระต่าย",
    "European rabbit": "กระต่ายยุโรป",
    "Rat": "หนูท่อ",
    "Brown rat": "หนูสีน้ำตาล",
    "Mouse": "หนู",
    "House mouse": "หนูบ้าน",
    "House mice": "หนูบ้าน",
    "Golden hamster": "แฮมสเตอร์ทอง",
    "Guinea pig": "หนูตะเภา",
    "European hedgehog": "เม่นยุโรป",
    "Little brown bat": "ค้างคาวสีน้ำตาลเล็ก",
    "Common vampire bat": "ค้างคาวแวมไพร์ธรรมดา",
    "Red deer": "กวางแดง",
    "Moose": "กวางมูส",
    "Reindeer": "กวางเรนเดียร์",
    "Wild yak": "จามรีป่า",
    "American bison": "ไบซันอเมริกัน",
    "Elephant": "ช้าง",
    "African elephant": "ช้างแอฟริกา",
    "Asian elephant": "ช้างเอเชีย",
    "Rhino": "แรด",
    "White rhinoceros": "แรดขาว",
    "Black rhinoceros": "แรดดำ",
    "Zebra": "ม้าลาย",
    "Plains zebra": "ม้าลายทุ่ง",
    "Hippopotamus": "ฮิปโปโปเตมัส",
    "Common hippopotamus": "ฮิปโปโปเตมัส",
    "Wild horse": "ม้าป่า",
    "Giraffe": "ยีราฟ",
    "Cheetah": "เสือชีต้า",
    "Leopard": "เสือดาว",
    "Lion": "สิงโต",
    "Jaguar": "เสือจากัวร์",
    "Polar bear": "หมีขั้วโลก",
    "Brown bear": "หมีสีน้ำตาล",
    "American black bear": "หมีดำอเมริกัน",
    "Giant panda": "แพนด้ายักษ์",
    "Red panda": "แพนด้าแดง",
    # --- birds ---
    "Chicken": "ไก่",
    "Wild turkey": "ไก่งวงป่า",
    "Common ostrich": "นกกระจอกเทศ",
    "Emperor penguin": "เพนกวินจักรพรรดิ",
    "Bald eagle": "นกอินทรีหัวขาว",
    "Golden eagle": "นกอินทรีทอง",
    "Owl": "นกฮูก",
    "Barn owl": "นกแสก",
    "Raven": "อีกา / กา",
    "Pigeon": "นกพิราบ",
    # --- reptiles & amphibians ---
    "Snake": "งู",
    "Lizard": "จิ้งจก",
    "Turtle": "เต่า",
    "Tortoise": "เต่าบก",
    "Sea turtle": "เต่าทะเล",
    "Loggerhead sea turtle": "เต่าหัวฆ้อน",
    "Crocodile": "จระเข้",
    "Komodo dragon": "มังกรโคโมโด",
    "Green iguana": "อีกัวนาเขียว",
    "Toad": "คางคก",
    "Axolotl": "แอกโซลอเติล",
    # --- invertebrates ---
    "Crab": "ปู",
    "Blue crab": "ปูม้า",
    "Shrimp": "กุ้ง",
    "Lobster": "กุ้งมังกร",
    "Squid": "หมึก",
    "Colossal squid": "หมึกโคลอสซัล",
    "Octopus": "หมึกยักษ์/หมึกสาย",
    "Cuttlefish": "หมึกกระดอง",
    "Honey bee": "ผึ้งน้ำผึ้ง",
    "Monarch butterfly": "ผีเสื้อจักรพรรดิ",
    "Common housefly": "แมลงวันบ้าน",
    "Seven-spotted ladybird": "เต่าทองเจ็ดจุด",
    "Praying mantis": "ตั๊กแตนตำข้าว",
    "Grasshopper": "ตั๊กแตน",
    "Emperor dragonfly": "แมลงปอบ้านจักรพรรดิ",
    "Mosquito": "ยุง",
    # --- plants ---
    "Rice": "ข้าว",
    "Maize": "ข้าวโพด",
    "Wheat": "ข้าวสาลี",
    "Barley": "ข้าวบาร์เลย์",
    "Sorghum": "ข้าวฟ่าง",
    "Sugarcane": "อ้อย",
    "Banana": "กล้วย",
    "Coconut": "มะพร้าว",
    "Oil palm": "ปาล์มน้ำมัน",
    "Date palm": "อินทผลัม",
    "Apple": "แอปเปิล",
    "Apple tree": "แอปเปิล",
    "Pear": "แพร์",
    "Peach": "พีช",
    "Cherry": "เชอร์รี",
    "Plum": "พลัม",
    "Grape": "องุ่น",
    "Strawberry": "สตรอว์เบอร์รี",
    "Tomato": "มะเขือเทศ",
    "Potato": "มันฝรั่ง",
    "Sweet potato": "มันเทศ",
    "Cassava": "มันสำปะหลัง",
    "Peanut": "ถั่วลิสง",
    "Common bean": "ถั่วแขก",
    "Green pea": "ถั่วลันเตา",
    "Chickpea": "ถั่วลูกไก่",
    "Soybean": "ถั่วเหลือง",
    "Carrot": "แครอท",
    "Radish": "หัวไชเท้า",
    "Onion": "หอมหัวใหญ่",
    "Garlic": "กระเทียม",
    "Cabbage": "กะหล่ำปลี",
    "Broccoli": "บรอกโคลี",
    "Cauliflower": "กะหล่ำดอก",
    "Lettuce": "ผักกาดหอม",
    "Spinach": "ผักโขม",
    "Water spinach": "ผักบุ้ง",
    "Cucumber": "แตงกวา",
    "Pumpkin": "ฟักทอง",
    "Watermelon": "แตงโม",
    "Papaya": "มะละกอ",
    "Mango": "มะม่วง",
    "Guava": "ฝรั่ง",
    "Avocado": "อะโวคาโด",
    "Durian": "ทุเรียน",
    "Rambutan": "เงาะ",
    "Longan": "ลำไย",
    "Lychee": "ลิ้นจี่",
    "Jackfruit": "ขนุน",
    "Pineapple": "สับปะรด",
    "Lemon": "เลมอน",
    "Orange": "ส้ม",
    "Coffee": "กาแฟ",
    "Cacao": "โกโก้ / ต้นโกโก้",
    "Tea plant": "ชา",
    "Arabidopsis": "อะราบิดอปซิส",
    "Tobacco": "ยาสูบ",
    "Cotton": "ฝ้าย",
    "Sunflower": "ทานตะวัน / ดอกทานตะวัน",
    "Rose": "กุหลาบ / ดอกกุหลาบ",
    "Nelumbo nucifera": "บัวหลวง",
    "Lotus": "บัวหลวง",
    "Indian lotus": "บัวหลวง",
    "Water lily": "บัวน้ำ",
    "Orchid": "กล้วยไม้ / ต้นกล้วยไม้",
    "Bamboo": "ไผ่ / ต้นไผ่",
    "Oak": "โอ๊ก / ต้นโอ๊ก",
    "Pine": "สน / ต้นสน",
    "Spruce": "สนสปรูซ / ต้นสนสปรูซ",
    "Fir": "สนเฟอร์",
    "Cedar": "ซีดาร์",
    "Maple": "เมเปิล / ต้นเมเปิล",
    "Birch": "เบิร์ช / ต้นเบิร์ช",
    "Eucalyptus": "ยูคาลิปตัส / ต้นยูคาลิปตัส",
    "Acacia": "อะคาเซีย / ต้นอะคาเซีย",
    "Neem": "สะเดา",
    "Teak": "สัก",
    "Rubber tree": "ยางพารา",
    "Flame tree": "หางนกยูงฝรั่ง",
}

# English (casefold) -> canonical English key
SPECIES_EN_KEYS = {name.casefold(): name for name in SPECIES_TH}
# Thai name or alias (casefold) -> canonical English key
THAI_TO_ENGLISH = {}
for _english, _thai in SPECIES_TH.items():
    THAI_TO_ENGLISH.setdefault(_thai.casefold(), _english)
    for _alias in re.split(r"\s*/\s*", _thai):
        if _alias:
            THAI_TO_ENGLISH.setdefault(_alias.casefold(), _english)

# =====================================================================
# UI TEXT
# =====================================================================
LANGS = {
    "ภาษาไทย": {
        # header
        "title": "การถอดรหัสดีเอ็นเอของมนุษย์ด้วยชีวสารสนเทศ",
        "subtitle": "เปรียบเทียบลำดับนิวคลีโอไทด์ของยีน ND5 ในไมโทคอนเดรียระหว่างสิ่งมีชีวิต ตารางความคล้ายคลึงของลำดับและแผนภูมิวิวัฒนาการ",
        "pills": ["ข้อมูลจาก NCBI", "ยีน ND5 ในไมโทคอนเดรีย", "Neighbor-Joining"],
        "kicker": "🧬 ชีวสารสนเทศ · ยีน ND5",
        "howto_title": "วิธีใช้งาน",
        "workflow_step1": "เปิดหมวดหมู่แล้วติ๊กเลือกสิ่งมีชีวิตอย่างน้อย 2 ชนิด",
        "workflow_step2": "กดปุ่ม \"ดึงข้อมูล\" แล้วรอแถบความคืบหน้าจนเสร็จ",
        "workflow_step3": "ดูตารางความคล้ายคลึงและแผนภูมิวิวัฒนาการในแท็บผลลัพธ์",
        "workflow_step4": "(ไม่บังคับ) ค้นหาและเพิ่มสิ่งมีชีวิตของคุณเองจาก NCBI",
        # sidebar
        "about_title": "เกี่ยวกับ",
        "nd5_note": "ND5 เป็นยีนที่อยู่ในจีโนมไมโทคอนเดรีย โปรแกรมจะสกัดลำดับนิวคลีโอไทด์ของยีน ND5 จากข้อมูลไมโทคอนเดรียใน NCBI เพื่อนำมาเปรียบเทียบระหว่างสิ่งมีชีวิต",
        "feedback_text": "หากท่านใช้งานเว็บแอปพลิเคชันแล้วและมีข้อเสนอแนะหรือคำติชม กรุณาตอบแบบฟอร์ม",
        "feedback_button": "ส่งความคิดเห็น",
        # step 1
        "section_step": "ขั้นตอนที่ {n}",
        "section_choose": "เลือกสิ่งมีชีวิต",
        "select_species": "เลือกอย่างน้อย 2 ชนิด แล้วกดดึงข้อมูล · มีให้เลือก {n} ชนิด",
        "need_two": "กรุณาเลือกสิ่งมีชีวิตอย่างน้อย 2 ชนิด",
        "your_species": "สายพันธุ์ของคุณ",
        "fetch": "ดึงข้อมูล",
        "select_all": "เลือกทั้งหมด",
        "clear": "ล้างการเลือก",
        # add species
        "add_species": "➕ เพิ่มสิ่งมีชีวิตของคุณเอง",
        "search_species": "ค้นหาสิ่งมีชีวิตจาก NCBI",
        "search_placeholder": "ชื่อสามัญ ชื่อวิทยาศาสตร์ หรือชื่อภาษาไทย",
        "search_button": "ค้นหา",
        "searching": "กำลังค้นหาข้อมูล...",
        "search_results": "ผลการค้นหา",
        "no_search_results": "ไม่พบข้อมูล",
        "thai_search_no_results": "ไม่พบข้อมูล ND5 ที่ตรงกับคำค้นหาภาษาไทยนี้ กรุณาใช้ชื่อสามัญภาษาอังกฤษหรือชื่อวิทยาศาสตร์ ขออภัยในความไม่สะดวก",
        "search_failed": "ค้นหา NCBI ไม่สำเร็จ กรุณาลองอีกครั้ง",
        "search_required": "กรุณากรอกชื่อสามัญหรือชื่อวิทยาศาสตร์",
        "add_selected_species": "เพิ่มสิ่งมีชีวิตที่เลือก",
        "no_species_selected": "กรุณาเลือกอย่างน้อยหนึ่งชนิด",
        "advanced_accession": "ขั้นสูง: กรอก NCBI Accession ของจีโนมไมโทคอนเดรีย",
        "advanced_accession_help": "ใช้ NCBI nucleotide/GenBank accession ของจีโนมไมโทคอนเดรียเท่านั้น ไม่ใช่ Gene ID หรือ Gene FASTA URL",
        "accession_number": "หมายเลข NCBI nucleotide accession",
        "accession_example": "เช่น NC_012920.1",
        "accession_required": "กรุณาระบุหมายเลข NCBI Accession",
        "add_species_button": "เพิ่มสิ่งมีชีวิต",
        "validating_accession": "กำลังตรวจสอบข้อมูล...",
        "species_added": "เพิ่มสิ่งมีชีวิตแล้ว เลือกได้จากหมวด \"สายพันธุ์ของคุณ\"",
        "invalid_accession": "ไม่พบข้อมูลยีน ND5 ใน accession นี้",
        "species_exists": "สิ่งมีชีวิตนี้มีอยู่ในรายการแล้ว",
        # fetching
        "fetch_progress": "กำลังดึงข้อมูล ND5: {name}",
        "computing": "กำลังเปรียบเทียบลำดับ...",
        "need_two_valid": "ต้องมีลำดับ ND5 ที่ใช้งานได้อย่างน้อย 2 ลำดับ",
        "missing_nd5": "⚠️ สิ่งมีชีวิตต่อไปนี้ไม่พบข้อมูล ND5 ในฐานข้อมูล NCBI:",
        "tree_filter_note": "สิ่งมีชีวิตที่เพิ่มเองจะยังสามารถดูผลการเปรียบเทียบได้ แต่จะไม่ถูกนำไปใช้ในแผนภูมิวิวัฒนาการหลัก หากต้องการให้แสดงในแผนภูมิ กรุณาเลือกสิ่งมีชีวิตจากรายการที่มีอยู่แล้ว",
        # step 2: results
        "section_results": "ผลการวิเคราะห์",
        "no_results": "เลือกสิ่งมีชีวิตแล้วกดดึงข้อมูล เพื่อดูผลการวิเคราะห์ที่นี่",
        "stat_species": "จำนวนที่เปรียบเทียบ",
        "stat_avg": "ความคล้ายคลึงเฉลี่ย",
        "stat_length": "ความยาว ND5",
        "closest_pair": "คู่ที่คล้ายกันมากที่สุด",
        "tab_similarity": "📊 ความคล้ายคลึง",
        "tab_tree": "🌳 แผนภูมิวิวัฒนาการ",
        "tab_sequences": "🧬 ลำดับเบส",
        "identity": "ตารางความคล้ายคลึงของลำดับนิวคลีโอไทด์ของ ND5 (%)",
        "legend_title": "ระดับความคล้ายคลึง:",
        "view_label": "แสดงแบบ",
        "view_list": "รายการ",
        "view_table": "ตาราง",
        "compare_against": "เปรียบเทียบกับ",
        "list_caption": "เรียงจากคล้ายคลึงมากที่สุดไปน้อยที่สุด",
        "table_hint": "เลื่อนซ้าย-ขวาเพื่อดูทั้งตาราง · หมายเลขคอลัมน์ตรงกับหมายเลขแถว",
        "download_heatmap": "ดาวน์โหลดตารางความคล้ายคลึง (PNG)",
        "pair_title": "เปรียบเทียบทีละคู่",
        "pair_caption": "เลือกสิ่งมีชีวิตสองชนิดเพื่อดูความคล้ายคลึงของ ND5",
        "species_a": "สิ่งมีชีวิตที่ 1",
        "species_b": "สิ่งมีชีวิตที่ 2",
        "pick_different": "กรุณาเลือกสิ่งมีชีวิตที่แตกต่างกัน",
        "level_identical": "เหมือนกันทุกประการ",
        "level_identical_desc": "ไม่มีความแตกต่างในลำดับที่วิเคราะห์",
        "level_nearly": "แทบจะเหมือนกัน",
        "level_nearly_desc": "มีความแตกต่างกันน้อยมาก",
        "level_high": "ใกล้เคียงมาก",
        "level_high_desc": "มีความใกล้เคียงกันของลำดับสูง",
        "level_moderate": "ใกล้เคียงกันในระดับปานกลาง",
        "level_moderate_desc": "พบความแตกต่างของลำดับบางส่วน",
        "level_low": "ใกล้เคียงในระดับต่ำ",
        "level_low_desc": "การแยกกันของสายพันธุ์ที่ชัดเจน",
        "level_divergent": "แตกต่างกันอย่างมาก",
        "level_divergent_desc": "พบความแตกต่างของลำดับในระดับสูง",
        # tree
        "phylo_tree": "แผนภูมิวิวัฒนาการจากลำดับ ND5",
        "no_tree": "ต้องมีสิ่งมีชีวิตจากรายการหลักอย่างน้อย 2 ชนิด จึงจะสร้างแผนภูมิวิวัฒนาการได้",
        "tree_description": "สิ่งมีชีวิตที่แตกแขนงจากจุดเดียวกันล่าสุดมีความสัมพันธ์ใกล้ชิดกันมากกว่า ส่วนความยาวกิ่งแสดงความแตกต่างของลำดับ ND5",
        "branch_length_note": "ความยาวกิ่งแสดงระดับการเปลี่ยนแปลงของลำดับ DNA ยีน ND5 โดยกิ่งยิ่งสั้นแสดงว่ามีการเปลี่ยนแปลงน้อย และกิ่งยิ่งยาวแสดงว่ามีการเปลี่ยนแปลงมาก ทั้งนี้ ความใกล้ชิดทางวิวัฒนาการต้องพิจารณาจากโครงสร้างการแตกแขนงและบรรพบุรุษร่วมด้วย ไม่ใช่ความยาวกิ่งเพียงอย่างเดียว\n\nหมายเหตุ: แผนภูมินี้แสดงความสัมพันธ์จากยีน ND5 ในไมโทคอนเดรียเพียงยีนเดียว จึงเป็นเพียงการประมาณความสัมพันธ์ทางวิวัฒนาการ ไม่สามารถใช้ยืนยันความใกล้ชิดทางวิวัฒนาการโดยรวมของสิ่งมีชีวิตได้",
        "taxa_axis": "สิ่งมีชีวิต",
        "branch_axis": "ความยาวกิ่ง",
        "download_tree": "ดาวน์โหลดแผนภูมิวิวัฒนาการ (PNG)",
        # sequences
        "col_species": "สิ่งมีชีวิต",
        "col_accession": "Accession",
        "col_length": "ความยาว (bp)",
        "col_gc": "GC (%)",
        "preview": "ดูตัวอย่างลำดับเบส (120 เบสแรก)",
        "download_nd5": "ดาวน์โหลดลำดับ ND5 (FASTA)",
        "footer": "ข้อมูลลำดับจาก NCBI GenBank · ผลลัพธ์อ้างอิงจากยีน ND5 เพียงยีนเดียว",
    },
    "English": {
        # header
        "title": "ND5 Phylogenetic Explorer",
        "subtitle": "Compare mitochondrial ND5 nucleotide sequences across species — sequence similarity matrix and phylogenetic tree.",
        "pills": ["Data from NCBI", "Mitochondrial ND5 gene", "Neighbor-Joining"],
        "kicker": "🧬 Bioinformatics · ND5 gene",
        "howto_title": "How to use",
        "workflow_step1": "Open a group and tick at least two species.",
        "workflow_step2": "Press Fetch and wait for the progress bar to finish.",
        "workflow_step3": "Explore the similarity matrix and tree in the result tabs.",
        "workflow_step4": "(Optional) Search NCBI to add your own species.",
        # sidebar
        "about_title": "About",
        "nd5_note": "ND5 is a gene in the mitochondrial genome. The app extracts the ND5 nucleotide sequence from mitochondrial records in NCBI and compares it across species.",
        "feedback_text": "Used the app? Feedback and suggestions are very welcome.",
        "feedback_button": "Give feedback",
        # step 1
        "section_step": "Step {n}",
        "section_choose": "Choose species",
        "select_species": "Pick at least two, then press Fetch · {n} species available",
        "need_two": "Please select at least two species.",
        "your_species": "Your species",
        "fetch": "Fetch",
        "select_all": "Select all",
        "clear": "Clear",
        # add species
        "add_species": "➕ Add your own species",
        "search_species": "Search NCBI for a species",
        "search_placeholder": "Common, scientific, or Thai name",
        "search_button": "Search",
        "searching": "Searching mitochondrial records for annotated ND5...",
        "search_results": "Search results",
        "no_search_results": "No mitochondrial genomes with annotated ND5 were found.",
        "thai_search_no_results": "No ND5 records matched that Thai term. Try an English common name or scientific name.",
        "search_failed": "NCBI search failed. Please try again.",
        "search_required": "Enter a common or scientific name.",
        "add_selected_species": "Add selected species",
        "no_species_selected": "Select at least one species.",
        "advanced_accession": "Advanced: enter a mitochondrial NCBI accession",
        "advanced_accession_help": "Use a mitochondrial nucleotide/GenBank accession only; not a Gene ID or Gene FASTA URL.",
        "accession_number": "NCBI mitochondrial nucleotide accession",
        "accession_example": "e.g. NC_012920.1",
        "accession_required": "Please enter an NCBI accession number.",
        "add_species_button": "Add species",
        "validating_accession": "Validating ND5 record...",
        "species_added": "Species added. Select them from the \"Your species\" group.",
        "invalid_accession": "No ND5 annotation was found for that accession.",
        "species_exists": "This species is already available.",
        # fetching
        "fetch_progress": "Fetching ND5: {name}",
        "computing": "Comparing sequences...",
        "need_two_valid": "At least two valid ND5 sequences are required.",
        "missing_nd5": "⚠️ The following species do not have ND5 data in NCBI:",
        "tree_filter_note": "Custom-added taxa remain available for sequence comparison results but are excluded from the main phylogenetic tree. To include a taxon in the main tree, select a species from the supported main-species list.",
        # step 2: results
        "section_results": "Results",
        "no_results": "Select species and press Fetch to see the analysis here.",
        "stat_species": "Species compared",
        "stat_avg": "Average similarity",
        "stat_length": "ND5 length",
        "closest_pair": "Most similar pair",
        "tab_similarity": "📊 Similarity",
        "tab_tree": "🌳 Phylogenetic tree",
        "tab_sequences": "🧬 Sequences",
        "identity": "ND5 Nucleotide Sequence Similarity Matrix (%)",
        "legend_title": "Similarity scale:",
        "view_label": "Show as",
        "view_list": "List",
        "view_table": "Table",
        "compare_against": "Compare with",
        "list_caption": "Sorted from most to least similar",
        "table_hint": "Swipe sideways to see the whole table · column numbers match the row numbers",
        "download_heatmap": "Download similarity table (PNG)",
        "pair_title": "Compare a pair",
        "pair_caption": "Select two species to compare their ND5 similarity score.",
        "species_a": "Species A",
        "species_b": "Species B",
        "pick_different": "Select two different species.",
        "level_identical": "Identical",
        "level_identical_desc": "No differences in the analyzed sequence.",
        "level_nearly": "Nearly identical",
        "level_nearly_desc": "Minimal differences in the analyzed sequence.",
        "level_high": "Highly similar",
        "level_high_desc": "Very closely related based on sequence similarity.",
        "level_moderate": "Moderately similar",
        "level_moderate_desc": "Shows some sequence divergence.",
        "level_low": "Low similarity",
        "level_low_desc": "Noticeable divergence between species.",
        "level_divergent": "Divergent",
        "level_divergent_desc": "Shows substantial sequence divergence.",
        # tree
        "phylo_tree": "Phylogenetic Tree from ND5 Sequences",
        "no_tree": "At least two species from the main list are needed to build the phylogenetic tree.",
        "tree_description": "Species that branch from a more recent common node are more closely related in this ND5-based tree. Branch length shows estimated ND5 sequence change.",
        "branch_length_note": "Branch length reflects the degree of ND5 sequence variation. Shorter branches indicate fewer sequence changes, while longer branches indicate more changes. Evolutionary relatedness should be interpreted using tree topology, shared common ancestry, and branch lengths together.\n\nCaution: This tree is an estimate based solely on the mitochondrial ND5 gene. It cannot establish overall evolutionary relationships or replace analyses based on multiple genes or whole genomes.",
        "taxa_axis": "Species",
        "branch_axis": "Branch length",
        "download_tree": "Download phylogenetic tree (PNG)",
        # sequences
        "col_species": "Species",
        "col_accession": "Accession",
        "col_length": "Length (bp)",
        "col_gc": "GC (%)",
        "preview": "Preview sequences (first 120 bases)",
        "download_nd5": "Download ND5 sequences (FASTA)",
        "footer": "Sequence data from NCBI GenBank · Results are based on a single gene (ND5)",
    },
}

# (min score, colour, LANGS key prefix) — checked top to bottom
SIMILARITY_LEVELS = [
    (100.0, "#22c55e", "identical"),
    (98.0, "#22c55e", "nearly"),
    (95.0, "#4ade80", "high"),
    (85.0, "#facc15", "moderate"),
    (70.0, "#fb923c", "low"),
    (0.0, "#f87171", "divergent"),
]

# Heatmap colour bands
HEATMAP_BOUNDS = [75, 82, 88, 93, 97, 100]
HEATMAP_COLORS = ["#d73027", "#fc8d59", "#fee08b", "#91cf60", "#1a9850"]
HEATMAP_DIAGONAL = "#0f6b35"


# =====================================================================
# NAME / QUERY HELPERS
# =====================================================================
def normalize_label_value(value):
    return " ".join(re.sub(r"[^a-z0-9]+", " ", (value or "").lower()).split())


def normalized_species_key(name):
    """'Pan troglodytes verus (x)' -> 'pan troglodytes'."""
    cleaned = TRAILING_PARENS.sub("", re.sub(r"\s+", " ", (name or "").strip()))
    return " ".join(cleaned.split()[:2]).casefold()


def short_name(full_label):
    """'Human (Homo sapiens)' -> 'Human'."""
    return TRAILING_PARENS.sub("", full_label).strip()


def scientific_name_of(full_label):
    """'Human (Homo sapiens)' -> 'Homo sapiens' (or '' if none)."""
    match = TRAILING_PARENS.search(full_label or "")
    return match.group(1).strip() if match else ""


def capitalize_first(text):
    return text[:1].upper() + text[1:] if text else text


def normalize_ncbi_identifier(value):
    text = (value or "").strip()
    lowered = text.lower()
    for marker in ("/gene/", "/nuccore/"):
        if f"ncbi.nlm.nih.gov{marker}" in lowered:
            return text.split(marker, 1)[1].split("/", 1)[0].strip()
    if "ncbi.nlm.nih.gov/" in lowered:
        return ""
    return text


def is_valid_ncbi_nucleotide_accession(value):
    """RefSeq (NC_012920.1) or GenBank (MN123456.1, AB012345) style accessions."""
    accession = normalize_ncbi_identifier(value)
    return bool(re.fullmatch(r"(?i)(?:[A-Z]{2}_\d{6,9}|[A-Z]{1,2}\d{5,8})(?:\.\d+)?", accession))


def normalize_search_query(search_query):
    query = re.sub(r"\s+", " ", str(search_query or "").strip().replace('"', " "))
    if not query:
        return ""

    identifier = normalize_ncbi_identifier(query)
    if identifier and identifier != query:
        query = identifier
    if "ncbi.nlm.nih.gov/gene/" in query.lower() or re.fullmatch(r"\d+", query):
        return ""

    # "Human (Homo sapiens)" -> prefer the scientific name in brackets
    match = re.search(r"\(([^()]+)\)", query)
    if match and re.search(r"[A-Za-z]", match.group(1)):
        query = match.group(1).strip()
    query = TRAILING_PARENS.sub("", query).strip()

    return THAI_TO_ENGLISH.get(query.casefold(), query)


def translate_common_species_name(species_name, language):
    """Return the Thai or canonical English name, or the input unchanged."""
    if species_name is None:
        return ""

    name = short_name(str(species_name).strip()).casefold()
    if name.startswith("domestic "):
        name = name[len("domestic "):]

    english = SPECIES_EN_KEYS.get(name) or THAI_TO_ENGLISH.get(name)
    if not english:
        # simple plural -> singular
        for candidate in (name[:-3] + "y" if name.endswith("ies") else None,
                          name[:-2] if name.endswith("es") else None,
                          name[:-1] if name.endswith("s") else None):
            if candidate and candidate in SPECIES_EN_KEYS:
                english = SPECIES_EN_KEYS[candidate]
                break

    if not english:
        return species_name
    return SPECIES_TH[english] if language == "ภาษาไทย" else english


def is_tree_eligible_species(species_label):
    label = (species_label or "").strip()
    if not label:
        return False
    key = normalized_species_key(scientific_name_of(label) or label)
    return any(key == prefix or key.startswith(f"{prefix} ") for prefix in PRIMATE_TAXON_PREFIXES)


# =====================================================================
# NCBI: TAXONOMY
# =====================================================================
def _taxon_common_name(taxon):
    other_names = taxon.get("OtherNames", {}) or {}
    candidates = other_names.get("CommonName", [])
    if isinstance(candidates, str):
        candidates = [candidates]
    name = next((str(n).strip() for n in candidates if n and str(n).strip()), "")
    return name or (other_names.get("GenbankCommonName") or "").strip()


@st.cache_data(ttl=3600, show_spinner=False)
def taxonomy_matches(query):
    normalized = normalize_search_query(query)
    if not normalized:
        return []

    matches = []
    for field in ("Scientific Name", "Common Name", "All Names", "Organism"):
        try:
            with Entrez.esearch(db="taxonomy", term=f'"{normalized}"[{field}]', retmax=20) as handle:
                ids = Entrez.read(handle).get("IdList", [])
            if not ids:
                continue
            with Entrez.efetch(db="taxonomy", id=",".join(ids), retmode="xml") as handle:
                taxa = Entrez.read(handle)
        except NCBI_ERRORS:
            continue

        for taxon in taxa:
            matches.append({
                "scientific_name": (taxon.get("ScientificName") or "").strip(),
                "common_name": _taxon_common_name(taxon),
            })
    return matches


def resolve_taxonomy_species_name(query):
    normalized = normalize_search_query(query)
    if not normalized:
        return ""

    raw = normalized.casefold()
    best_score, best = 0, None
    for match in taxonomy_matches(normalized):
        scientific = match["scientific_name"].casefold()
        common = (match["common_name"] or "").casefold()
        score = 0
        if scientific == raw:
            score += 100
        elif scientific.startswith(raw):
            score += 40
        if common == raw:
            score += 70
        elif common.startswith(raw):
            score += 30
        if score > best_score:
            best_score, best = score, match

    return (best or {}).get("scientific_name") or normalized


def resolve_taxonomy_common_name(scientific_name):
    normalized = normalize_search_query(scientific_name)
    for match in taxonomy_matches(normalized):
        if match["scientific_name"].casefold() != normalized.casefold():
            continue
        common = (match["common_name"] or "").strip()
        if common and common.casefold() != normalized.casefold():
            return common
    return ""


def build_species_label(scientific_name, common_name=None):
    scientific_name = (scientific_name or "").strip()
    if not scientific_name:
        return (common_name or "").strip()
    common = (common_name or "").strip() or resolve_taxonomy_common_name(scientific_name)
    if not common or common.casefold() == scientific_name.casefold():
        return scientific_name
    return f"{capitalize_first(common)} ({scientific_name})"


def find_fallback_common_name(scientific_name):
    override = SPECIES_COMMON_OVERRIDES.get(scientific_name.casefold())
    if override:
        return override
    parts = scientific_name.split()

    # 1) Subspecies -> try the parent species (e.g. "Papio hamadryas")
    if len(parts) > 2:
        time.sleep(0.35)  # be gentle with NCBI rate limits
        common = resolve_taxonomy_common_name(" ".join(parts[:2]))
        if common:
            return capitalize_first(common)

    # 2) Genus-level name, else 3) keep the scientific name
    if parts:
        return GENUS_COMMON_NAMES.get(parts[0].casefold(), scientific_name)
    return scientific_name


# =====================================================================
# NCBI: ND5 EXTRACTION + SEARCH
# =====================================================================
def feature_is_nd5(feature):
    if not feature or feature.type not in ND5_FEATURE_TYPES:
        return False
    return any(
        normalize_label_value(value) in ND5_GENE_ALIASES
        for qualifier in ("gene", "product", "note", "label")
        for value in feature.qualifiers.get(qualifier, [])
    )


def find_nd5_feature(record):
    """Prefer a CDS annotation, then gene, then anything else that is ND5."""
    if record is None:
        return None
    for feature_type in ND5_FEATURE_TYPES:
        for feature in record.features:
            if feature.type == feature_type and feature_is_nd5(feature):
                return feature
    return None


def is_clean_dna(sequence_text):
    return bool(re.fullmatch(r"[ACGTN]+", re.sub(r"\s+", "", sequence_text.upper())))


def score_nd5_candidate(record, feature, sequence):
    score = {"CDS": 50, "gene": 25}.get(feature.type, 0)
    description = (record.description or "").lower()
    if "mitochond" in description:
        score += 30 if "complete" in description else 15
    if record.id.startswith("NC_"):
        score += 10
    if 1200 <= len(sequence) <= 2400:
        score += 20
    return score


def fetch_genbank_record(accession):
    with Entrez.efetch(db="nucleotide", id=accession, rettype="gb", retmode="text") as handle:
        return SeqIO.read(handle, "genbank")


@st.cache_data(show_spinner=False)
def extract_nd5_cached(accession):
    """Return the ND5 nucleotide sequence (str) for an accession, or None."""
    accession = (accession or "").strip()
    if not accession:
        return None
    try:
        record = fetch_genbank_record(accession)
    except NCBI_ERRORS as error:
        print(f"ND5 extraction failed for {accession}: {error}")
        return None

    feature = find_nd5_feature(record)
    if feature is None:
        return None
    sequence = str(feature.extract(record.seq)).upper()
    if len(sequence) < 200 or not is_clean_dna(sequence):
        return None
    return sequence


@st.cache_data(ttl=3600, show_spinner=False)
def search_nd5_species(search_query):
    """Search NCBI nucleotide for mitochondrial records with an ND5 annotation.

    Returns one best record per species, as dicts.
    """
    query = normalize_search_query(search_query)
    if not query:
        return []

    organism = resolve_taxonomy_species_name(query) or query
    if THAI_CHARS.search(query) and organism.casefold() == query.casefold():
        return []  # untranslated Thai: NCBI would not understand it

    gene_clause = " OR ".join([
        '"ND5"[Gene]', '"NADH dehydrogenase subunit 5"[Gene]', '"NAD5"[Gene]',
        '"ND5"[Title]', '"NADH dehydrogenase subunit 5"[Title]',
    ])
    term = f'"{organism}"[Organism] AND mitochondrion[filter] AND ({gene_clause})'

    try:
        with Entrez.esearch(db="nucleotide", term=term, retmax=100, sort="relevance") as handle:
            identifiers = Entrez.read(handle).get("IdList", [])
    except NCBI_ERRORS:
        return []
    if not identifiers:
        return []

    best_by_species = {}
    try:
        with Entrez.efetch(db="nucleotide", id=",".join(identifiers), rettype="gb", retmode="text") as handle:
            for record in SeqIO.parse(handle, "genbank"):
                feature = find_nd5_feature(record)
                if feature is None:
                    continue
                sequence = str(feature.extract(record.seq)).upper()
                if len(sequence) < 1000 or not is_clean_dna(sequence):
                    continue

                scientific_name = record.annotations.get("organism", "").strip()
                if not scientific_name:
                    continue

                source = next((f for f in record.features if f.type == "source"), None)
                qualifiers = source.qualifiers if source else {}
                taxon_id = next(
                    (ref.partition(":")[2] for ref in qualifiers.get("db_xref", []) if ref.startswith("taxon:")),
                    "",
                )
                candidate = {
                    "scientific_name": scientific_name,
                    "accession": record.id,
                    "source_common_name": qualifiers.get("common", [""])[0].strip(),
                    "taxon_id": taxon_id,
                    "record_status": (
                        "complete mitochondrial genome"
                        if "complete" in (record.description or "").lower()
                        else "mitochondrial record"
                    ),
                    "nd5_length": len(sequence),
                    "score": score_nd5_candidate(record, feature, sequence),
                }
                key = normalized_species_key(scientific_name)
                current = best_by_species.get(key)
                if current is None or candidate["score"] > current["score"]:
                    best_by_species[key] = candidate
    except NCBI_ERRORS:
        return []

    ranked = sorted(best_by_species.values(), key=lambda c: (c["score"], c["nd5_length"]), reverse=True)

    # One batched taxonomy call for common names
    taxonomy_common_names = {}
    taxon_ids = list(dict.fromkeys(c["taxon_id"] for c in ranked if c["taxon_id"]))
    if taxon_ids:
        try:
            with Entrez.efetch(db="taxonomy", id=",".join(taxon_ids), retmode="xml") as handle:
                for taxon in Entrez.read(handle):
                    name = _taxon_common_name(taxon)
                    if name:
                        taxonomy_common_names[str(taxon["TaxId"])] = name
        except NCBI_ERRORS:
            pass

    builtin_by_scientific = {
        scientific_name_of(label).casefold(): short_name(label) for label in BUILTIN_SPECIES
    }

    results = []
    for candidate in ranked:
        scientific_name = candidate["scientific_name"]
        common_name = candidate["source_common_name"] or taxonomy_common_names.get(candidate["taxon_id"], "")
        used_fallback = False
        if not common_name or common_name.casefold() == scientific_name.casefold():
            common_name = find_fallback_common_name(scientific_name)
            used_fallback = True
        if scientific_name.casefold() in builtin_by_scientific:
            common_name = builtin_by_scientific[scientific_name.casefold()]
            used_fallback = False

        results.append({
            "common_name": capitalize_first(common_name or scientific_name),
            "scientific_name": scientific_name,
            "accession": candidate["accession"],
            "record_status": candidate["record_status"],
            "nd5_length": candidate["nd5_length"],
            "is_fallback_name": used_fallback,
        })

    exact = [
        r for r in results
        if (r["common_name"].casefold() == query.casefold() and not r["is_fallback_name"])
        or r["scientific_name"].casefold() == organism.casefold()
    ]
    return exact[:1] if exact else results


# =====================================================================
# ANALYSIS
# =====================================================================
_ALIGNER = PairwiseAligner()
_ALIGNER.mode = "global"
_ALIGNER.match_score = 2
_ALIGNER.mismatch_score = -1
_ALIGNER.open_gap_score = -5
_ALIGNER.extend_gap_score = -0.5


@st.cache_data(show_spinner=False, max_entries=2000)
def percent_identity(seq1, seq2):
    """% identical bases over aligned (non-gap) columns."""
    alignment = _ALIGNER.align(seq1, seq2)[0]
    matches = valid = 0
    aligned_rows = [
        line
        for line in alignment.format("fasta").splitlines()
        if line and not line.startswith(">")
    ]
    for base1, base2 in zip(aligned_rows[0], aligned_rows[1]):
        if base1 == "-" or base2 == "-":
            continue
        valid += 1
        matches += base1 == base2
    return round(matches / valid * 100, 2) if valid else 0.0


def gc_content(sequence):
    sequence = sequence.upper().replace("-", "")
    return round((sequence.count("G") + sequence.count("C")) / len(sequence) * 100, 2) if sequence else 0.0


def build_nj_tree(identity_df):
    names = list(identity_df.index)
    values = identity_df.to_numpy(dtype=float)
    lower_triangle = [[1.0 - values[i, j] / 100.0 for j in range(i + 1)] for i in range(len(names))]
    tree = DistanceTreeConstructor().nj(DistanceMatrix(names, lower_triangle))
    tree.ladderize()
    for clade in tree.find_clades():
        if clade.name and clade.name.startswith("Inner"):
            clade.name = None
    return tree


def similarity_level(score):
    for threshold, color, key in SIMILARITY_LEVELS:
        if score >= threshold:
            return color, key
    return SIMILARITY_LEVELS[-1][1], SIMILARITY_LEVELS[-1][2]


HEATMAP_CMAP = mcolors.ListedColormap(HEATMAP_COLORS)
HEATMAP_CMAP.set_under(HEATMAP_COLORS[0])
HEATMAP_CMAP.set_over(HEATMAP_DIAGONAL)
HEATMAP_NORM = mcolors.BoundaryNorm(HEATMAP_BOUNDS, HEATMAP_CMAP.N)


def heatmap_cell_colors(value):
    """(background hex, readable text hex) for a similarity value."""
    r, g, b, _ = HEATMAP_CMAP(HEATMAP_NORM(value))
    ink = "#111827" if 0.299 * r + 0.587 * g + 0.114 * b > 0.55 else "#ffffff"
    return mcolors.to_hex((r, g, b)), ink


def heatmap_png(identity_df, labels, title):
    """Render the similarity matrix as a PNG (for download / reports)."""
    n = len(labels)
    cell_font = max(6, min(11, int(15 - n * 0.4)))
    fig, ax = plt.subplots(figsize=(max(7, n * 0.85), max(5.5, n * 0.65)), dpi=150, facecolor=C["SURFACE"])
    ax.set_facecolor(C["SURFACE"])
    ax.imshow(identity_df.to_numpy(), cmap=HEATMAP_CMAP, norm=HEATMAP_NORM, aspect="auto")
    ax.set_xticks(np.arange(n), labels=labels, rotation=45, ha="right", fontsize=11, color=C["MUTED"])
    ax.set_yticks(np.arange(n), labels=labels, fontsize=11, color=C["MUTED"])
    ax.tick_params(length=0)
    ax.set_title(title, pad=12, fontsize=14, color=C["TEXT"])
    for i in range(n):
        for j in range(n):
            value = identity_df.iat[i, j]
            ax.text(j, i, f"{value:.1f}", ha="center", va="center", fontsize=cell_font,
                    color=heatmap_cell_colors(value)[1])
    ax.set_xticks(np.arange(-0.5, n, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n, 1), minor=True)
    ax.grid(which="minor", color=C["SURFACE"], linewidth=2)
    ax.tick_params(which="minor", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.tight_layout()
    buffer = BytesIO()
    fig.savefig(buffer, format="png", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    return buffer.getvalue()


def build_fasta(seqs, accessions):
    lines = []
    for name, seq in seqs.items():
        lines.append(f">{name} | ND5 from {accessions.get(name, '')}")
        lines.extend(seq[i:i + 70] for i in range(0, len(seq), 70))
    return ("\n".join(lines) + "\n").encode("utf-8")


# =====================================================================
# SESSION STATE + SPECIES LIST
# =====================================================================
st.session_state.setdefault("custom_species_accessions", {})


def is_phone_browser():
    try:
        user_agent = st.context.headers.get("User-Agent", "") or ""
    except Exception:
        return False
    return bool(re.search(r"Mobi|Android|iPhone|iPod", user_agent))


IS_PHONE = is_phone_browser()

species_accessions = dict(BUILTIN_SPECIES)
species_accessions.update(st.session_state["custom_species_accessions"])

# ----- sidebar -----
with st.sidebar:
    language = st.selectbox("Language / ภาษา", ["English", "ภาษาไทย"], index=1, key="language")
    T = LANGS[language]
    st.markdown(f"### {T['about_title']}")
    st.caption(T["nd5_note"])
    st.markdown("---")
    st.caption(T["feedback_text"])
    st.link_button(T["feedback_button"], FEEDBACK_URL)


def tr(key, **kwargs):
    text = T[key]
    return text.format(**kwargs) if kwargs else text


# Display label per species in the current language (kept unique).
species_display = {}
_used = set()
for full_name, accession in species_accessions.items():
    label = translate_common_species_name(short_name(full_name), language)
    if label.casefold() in _used:
        label = full_name
    if label.casefold() in _used:
        label = f"{full_name} [{accession}]"
    _used.add(label.casefold())
    species_display[full_name] = label


def display_name(full_name):
    return species_display.get(full_name) or translate_common_species_name(full_name, language)


def known_accessions_and_taxa():
    accessions = {acc.strip().casefold() for acc in species_accessions.values()}
    taxa = {normalized_species_key(scientific_name_of(name)) for name in species_accessions if scientific_name_of(name)}
    return accessions, taxa


def set_all_species(checked):
    for name in species_accessions:
        st.session_state[f"chk_{name}"] = checked


def add_custom_species(label, accession):
    st.session_state["custom_species_accessions"][label] = accession
    st.session_state["flash_success"] = "species_added"
    st.rerun()


# =====================================================================
# UI HELPERS
# =====================================================================
def section_header(number, title, icon):
    st.markdown(
        f'<div class="nd5-section"><div class="nd5-section-icon">{icon}</div><div>'
        f'<span class="nd5-section-num">{html.escape(tr("section_step", n=number))}</span>'
        f'<span class="nd5-section-title">{html.escape(title)}</span></div></div>',
        unsafe_allow_html=True,
    )


def stat_cards(items):
    cards = "".join(
        f'<div class="nd5-stat"><span class="nd5-stat-icon">{icon}</span>'
        f'<div class="nd5-stat-label">{html.escape(label)}</div>'
        f'<div class="nd5-stat-value">{html.escape(value)}</div></div>'
        for icon, label, value in items
    )
    st.markdown(f'<div class="nd5-stats">{cards}</div>', unsafe_allow_html=True)


# ----- illustrations (inline SVG, so they work offline and in both languages) -----
BASE_COLORS = ["#22c55e", "#0ea5e9", "#facc15", "#f472b6"]  # A, C, G, T


def helix_svg():
    """Animated DNA double helix for the hero (scrolls sideways, rungs pulse)."""
    period, amp, mid = 60, 38, 70
    xs = range(0, 262, 2)
    strand_a = " ".join(f"{x},{mid + amp * np.sin(2 * np.pi * x / period):.1f}" for x in xs)
    strand_b = " ".join(f"{x},{mid - amp * np.sin(2 * np.pi * x / period):.1f}" for x in xs)
    rungs = []
    for k, x in enumerate(range(5, 262, 10)):
        y = amp * np.sin(2 * np.pi * x / period)
        color = BASE_COLORS[k % 4]
        rungs.append(
            f'<g class="rung" style="animation-delay:{(k % 6) * 0.4:.1f}s">'
            f'<line x1="{x}" y1="{mid + y:.1f}" x2="{x}" y2="{mid - y:.1f}" stroke="{color}" stroke-width="3" stroke-linecap="round"/>'
            f'<circle cx="{x}" cy="{mid + y:.1f}" r="3.2" fill="{color}"/><circle cx="{x}" cy="{mid - y:.1f}" r="3.2" fill="{color}"/></g>'
        )
    return (
        '<svg class="nd5-helix" viewBox="0 0 200 140" aria-hidden="true">'
        '<defs><clipPath id="nd5clip"><rect width="200" height="140"/></clipPath>'
        '<linearGradient id="nd5fade" x1="0" x2="1"><stop offset="0" stop-color="#fff" stop-opacity="0"/>'
        '<stop offset=".25" stop-color="#fff"/><stop offset="1" stop-color="#fff"/></linearGradient>'
        '<mask id="nd5mask"><rect width="200" height="140" fill="url(#nd5fade)"/></mask></defs>'
        '<g clip-path="url(#nd5clip)" mask="url(#nd5mask)"><g class="nd5-helix-track">'
        + "".join(rungs)
        + f'<polyline points="{strand_a}" fill="none" stroke="#86efac" stroke-width="3.5" stroke-linecap="round"/>'
        f'<polyline points="{strand_b}" fill="none" stroke="#7dd3fc" stroke-width="3.5" stroke-linecap="round"/>'
        "</g></g></svg>"
    )


def step_art_choose():
    """Mini picture of the category list with two species ticked."""
    rows = [("🧑", True, 70), ("🐒", True, 56), ("🦍", False, 64)]
    parts = ['<svg viewBox="0 0 200 110" aria-hidden="true">',
             '<rect x="8" y="6" width="184" height="98" rx="10" fill="#111827" stroke="#2b3646"/>']
    for k, (emoji, checked, bar) in enumerate(rows):
        y = 20 + k * 28
        if checked:
            parts.append(f'<rect x="20" y="{y}" width="16" height="16" rx="4" fill="#16a34a"/>'
                         f'<path d="M24 {y + 8} l3.5 3.5 l6 -7" stroke="#fff" stroke-width="2.4" fill="none" stroke-linecap="round" stroke-linejoin="round"/>')
        else:
            parts.append(f'<rect x="20.5" y="{y + 0.5}" width="15" height="15" rx="4" fill="none" stroke="#64748b" stroke-width="1.5"/>')
        parts.append(f'<text x="46" y="{y + 13}" font-size="14">{emoji}</text>'
                     f'<rect x="68" y="{y + 4}" width="{bar}" height="8" rx="4" fill="{"#e5e7eb" if checked else "#475569"}" opacity=".85"/>')
    parts.append('<path d="M150 58 l0 26 l7 -6 l5 11 l5 -2 l-5 -11 l9 -1 z" fill="#fff" stroke="#0b1120" stroke-width="1.5" stroke-linejoin="round"/>')
    parts.append("</svg>")
    return "".join(parts)


def step_art_fetch(button_label):
    """Mini picture of the Fetch button being clicked, with a progress bar."""
    label = html.escape(button_label)
    return (
        '<svg viewBox="0 0 200 110" aria-hidden="true">'
        '<rect x="30" y="18" width="140" height="36" rx="10" fill="#16a34a"/>'
        '<rect x="30" y="18" width="140" height="36" rx="10" fill="none" stroke="#86efac" stroke-opacity=".5" stroke-width="2"/>'
        f'<text x="100" y="41" font-size="15" font-weight="700" fill="#fff" text-anchor="middle">{label}</text>'
        '<path d="M138 40 l0 26 l7 -6 l5 11 l5 -2 l-5 -11 l9 -1 z" fill="#fff" stroke="#0b1120" stroke-width="1.5" stroke-linejoin="round"/>'
        '<rect x="46" y="82" width="108" height="8" rx="4" fill="#1f2937"/>'
        '<rect class="nd5-fill-bar" x="46" y="82" width="70" height="8" rx="4" fill="#22c55e"/>'
        '<text x="22" y="90" font-size="13">🧬</text>'
        "</svg>"
    )


def step_art_results():
    """Mini heatmap and tree, like the result tabs."""
    grid = [[4, 3, 1, 0], [3, 4, 1, 0], [1, 1, 4, 2], [0, 0, 2, 4]]
    palette = ["#d73027", "#fc8d59", "#fee08b", "#91cf60", "#1a9850"]
    cells = "".join(
        f'<rect x="{14 + c * 20}" y="{15 + r * 20}" width="18" height="18" rx="3" fill="{palette[v]}"/>'
        for r, row in enumerate(grid) for c, v in enumerate(row)
    )
    tree = (
        '<g stroke="#cbd5e1" stroke-width="2.2" fill="none" stroke-linecap="round">'
        '<path d="M112 55 H122 M122 32 V78 M122 32 H140 M122 78 H134 M140 22 V42 M140 22 H168 M140 42 H172 '
        'M134 68 V88 M134 68 H178 M134 88 H160"/></g>'
        '<g fill="#22c55e"><circle cx="168" cy="22" r="3.5"/><circle cx="172" cy="42" r="3.5"/>'
        '<circle cx="178" cy="68" r="3.5"/><circle cx="160" cy="88" r="3.5"/></g>'
    )
    return f'<svg viewBox="0 0 200 110" aria-hidden="true">{cells}{tree}</svg>'


def step_art_search(example_name):
    """Mini picture of the NCBI search box with a result being added."""
    name = html.escape(example_name)
    return (
        '<svg viewBox="0 0 200 110" aria-hidden="true">'
        '<rect x="14" y="14" width="172" height="32" rx="9" fill="#111827" stroke="#22c55e" stroke-width="1.5"/>'
        '<circle cx="32" cy="29" r="6.5" fill="none" stroke="#9ca3af" stroke-width="2"/>'
        '<path d="M37 34 l5 5" stroke="#9ca3af" stroke-width="2.2" stroke-linecap="round"/>'
        f'<text x="48" y="34" font-size="13" fill="#e5e7eb">{name}'
        '<tspan dx="3" fill="#22c55e" class="rung">|</tspan></text>'
        '<rect x="14" y="58" width="172" height="38" rx="9" fill="#111827" stroke="#2b3646"/>'
        '<text x="26" y="82" font-size="15">🐒</text>'
        '<rect x="50" y="68" width="70" height="7" rx="3.5" fill="#e5e7eb" opacity=".85"/>'
        '<rect x="50" y="80" width="50" height="6" rx="3" fill="#475569"/>'
        '<circle cx="166" cy="77" r="11" fill="#16a34a"/>'
        '<path d="M166 71 v12 M160 77 h12" stroke="#fff" stroke-width="2.4" stroke-linecap="round"/>'
        "</svg>"
    )


# =====================================================================
# HEADER
# =====================================================================
pills = "".join(f'<span class="nd5-pill">{html.escape(p)}</span>' for p in T["pills"])
st.markdown(
    '<div class="nd5-hero"><div class="nd5-hero-content">'
    f'<div class="nd5-kicker">{html.escape(T["kicker"])}</div>'
    f'<div class="nd5-title">{html.escape(T["title"])}</div>'
    f'<p class="nd5-sub">{html.escape(T["subtitle"])}</p>'
    f'<div class="nd5-pills">{pills}</div>'
    f"</div>{helix_svg()}</div>",
    unsafe_allow_html=True,
)

# ----- how to use (illustrated) -----
step_arts = [step_art_choose(), step_art_fetch(T["fetch"]), step_art_results(),
             step_art_search(translate_common_species_name("Mandrill", language))]
steps = "".join(
    f'<div class="nd5-step"><div class="nd5-step-art">{art}</div><div class="nd5-step-body">'
    f'<span class="nd5-step-num{" nd5-step-optional" if i == 4 else ""}">{i}</span>'
    f'<span class="nd5-step-text">{html.escape(T[f"workflow_step{i}"])}</span></div></div>'
    for i, art in enumerate(step_arts, start=1)
)
st.markdown(
    f'<div class="nd5-howto-title">💡 {html.escape(T["howto_title"])}</div><div class="nd5-steps">{steps}</div>',
    unsafe_allow_html=True,
)

# =====================================================================
# STEP 1: CHOOSE SPECIES
# =====================================================================
section_header(1, T["section_choose"], "🔬")
st.caption(tr("select_species", n=len(species_accessions)))

builtin_by_short = {short_name(name): name for name in BUILTIN_SPECIES}
categories = [
    (f"{icon}  {thai if language == 'ภาษาไทย' else english}", [builtin_by_short[m] for m in members if m in builtin_by_short])
    for icon, english, thai, members in CATEGORIES
]
if st.session_state["custom_species_accessions"]:
    categories.append(("⭐  " + T["your_species"], list(st.session_state["custom_species_accessions"])))

with st.form(key="species_form"):
    selected_species = []
    for category_label, members in categories:
        with st.expander(category_label, expanded=False):
            for full_name in members:
                if st.checkbox(display_name(full_name), key=f"chk_{full_name}"):
                    selected_species.append(full_name)

    fetch_col, all_col, clear_col = st.columns([2, 1.4, 1.4])
    with fetch_col:
        fetch_clicked = st.form_submit_button(T["fetch"], type="primary", width="stretch")
    with all_col:
        st.form_submit_button(T["select_all"], on_click=set_all_species, args=(True,), width="stretch")
    with clear_col:
        st.form_submit_button(T["clear"], on_click=set_all_species, args=(False,), width="stretch")

if flash := st.session_state.pop("flash_success", None):
    st.success(T[flash])

# ----- add your own species -----
with st.expander(T["add_species"], expanded=False):
    st.markdown(f"**🔎 {T['search_species']}**")
    with st.form(key="ncbi_search_form", border=False):
        query_col, button_col = st.columns([3, 1], vertical_alignment="bottom")
        with query_col:
            species_query = st.text_input(
                T["search_species"], placeholder=T["search_placeholder"],
                key="ncbi_species_query", label_visibility="collapsed",
            )
        with button_col:
            search_clicked = st.form_submit_button(T["search_button"], type="primary", width="stretch")

    if search_clicked:
        st.session_state.pop("ncbi_search_results", None)
        st.session_state.pop("ncbi_search_error", None)
        query = species_query.strip()
        if not query:
            st.session_state["ncbi_search_error"] = "search_required"
        else:
            english_query = THAI_TO_ENGLISH.get(query.casefold(), query)
            st.session_state["ncbi_search_unmapped_thai"] = bool(THAI_CHARS.search(query)) and english_query == query
            try:
                with st.spinner(T["searching"]):
                    st.session_state["ncbi_search_results"] = search_nd5_species(english_query)
            except NCBI_ERRORS:
                st.session_state["ncbi_search_error"] = "search_failed"

    if search_error := st.session_state.get("ncbi_search_error"):
        st.warning(T[search_error])

    search_results = st.session_state.get("ncbi_search_results")
    if search_results:
        st.markdown(f"**{T['search_results']}**")
        with st.form(key="ncbi_results_form"):
            chosen_results = []
            for result in search_results:
                label = translate_common_species_name(result["common_name"], language)
                if st.checkbox(label, key=f"ncbi_result_{result['accession']}"):
                    chosen_results.append(result)
                st.caption(" · ".join([
                    result["scientific_name"], result["record_status"],
                    f"{result['nd5_length']:,} bp", result["accession"],
                ]))
            add_results_clicked = st.form_submit_button(T["add_selected_species"], type="primary")

        if add_results_clicked:
            if not chosen_results:
                st.warning(T["no_species_selected"])
            else:
                known_accs, known_taxa = known_accessions_and_taxa()
                added = False
                for result in chosen_results:
                    accession = result["accession"].strip()
                    scientific = result["scientific_name"].strip()
                    taxon_key = normalized_species_key(scientific)
                    if accession.casefold() in known_accs or taxon_key in known_taxa:
                        continue
                    common = result["common_name"].strip() or scientific
                    label = f"{common} ({scientific})" if common.casefold() != scientific.casefold() else common
                    if label in species_accessions:
                        continue
                    st.session_state["custom_species_accessions"][label] = accession
                    known_accs.add(accession.casefold())
                    known_taxa.add(taxon_key)
                    added = True

                if added:
                    st.session_state.pop("ncbi_search_results", None)
                    st.session_state["flash_success"] = "species_added"
                    st.rerun()
                else:
                    st.warning(T["species_exists"])

    elif search_results is not None:
        st.info(T["thai_search_no_results"] if st.session_state.get("ncbi_search_unmapped_thai") else T["no_search_results"])

    # ----- advanced: add by accession -----
    with st.expander(T["advanced_accession"], expanded=False):
        st.caption(T["advanced_accession_help"])
        with st.form(key="advanced_accession_form", clear_on_submit=True, border=False):
            advanced_accession = st.text_input(T["accession_number"], placeholder=T["accession_example"])
            advanced_clicked = st.form_submit_button(T["add_species_button"])

        if advanced_clicked:
            accession = normalize_ncbi_identifier(advanced_accession.strip())
            known_accs, known_taxa = known_accessions_and_taxa()
            if not accession:
                st.warning(T["accession_required"])
            elif not is_valid_ncbi_nucleotide_accession(accession):
                st.warning(T["invalid_accession"])
            elif accession.casefold() in known_accs:
                st.warning(T["species_exists"])
            else:
                with st.spinner(T["validating_accession"]):
                    try:
                        record = fetch_genbank_record(accession)
                    except NCBI_ERRORS:
                        record = None
                    feature = find_nd5_feature(record)
                    if feature is None or len(feature.extract(record.seq)) < 200:
                        label = None
                    else:
                        scientific = record.annotations.get("organism", "").strip() or accession
                        label = build_species_label(scientific)
                if label is None:
                    st.warning(T["invalid_accession"])
                elif label in species_accessions or normalized_species_key(scientific) in known_taxa:
                    st.warning(T["species_exists"])
                else:
                    add_custom_species(label, record.id or accession)


# =====================================================================
# FETCH + COMPARE
# =====================================================================
def run_comparison(selected):
    seqs, accessions, missing = {}, {}, []
    progress = st.progress(0.0)
    for index, full_name in enumerate(selected, start=1):
        progress.progress((index - 1) / len(selected), text=tr("fetch_progress", name=display_name(full_name)))
        sequence = extract_nd5_cached(species_accessions[full_name])
        if sequence is None:
            missing.append(full_name)
        else:
            seqs[full_name] = sequence
            accessions[full_name] = species_accessions[full_name]

    if len(seqs) < 2:
        progress.empty()
        st.session_state.pop("comparison", None)
        st.warning(T["need_two_valid"])
        return

    names = list(seqs)
    total_pairs = len(names) * (len(names) - 1) // 2
    identity = np.eye(len(names)) * 100.0
    done = 0
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            identity[i, j] = identity[j, i] = percent_identity(seqs[names[i]], seqs[names[j]])
            done += 1
            progress.progress(done / total_pairs, text=T["computing"])
    progress.empty()

    identity_df = pd.DataFrame(identity, index=names, columns=names)
    tree_names = [name for name in names if is_tree_eligible_species(name)]
    tree = build_nj_tree(identity_df.loc[tree_names, tree_names]) if len(tree_names) >= 2 else None

    st.session_state["comparison"] = {
        "seqs": seqs,
        "accessions": accessions,
        "identity_df": identity_df,
        "tree": tree,
        "missing": missing,
        "excluded_from_tree": len(tree_names) != len(names),
    }


if fetch_clicked:
    if len(selected_species) < 2:
        st.warning(T["need_two"])
    else:
        run_comparison(selected_species)


# =====================================================================
# STEP 2: RESULTS
# =====================================================================
section_header(2, T["section_results"], "📈")
comparison = st.session_state.get("comparison")

if comparison is None:
    st.info(T["no_results"])
else:
    seqs = comparison["seqs"]
    identity_df = comparison["identity_df"]
    names = list(identity_df.index)
    n = len(names)

    if comparison["missing"]:
        st.warning(f"{T['missing_nd5']} " + ", ".join(display_name(m) for m in comparison["missing"]))
    if comparison["excluded_from_tree"]:
        st.info(T["tree_filter_note"])

    # ----- overview -----
    off_diagonal = identity_df.to_numpy()[~np.eye(n, dtype=bool)]
    lengths = [len(s) for s in seqs.values()]
    length_value = f"{min(lengths):,}–{max(lengths):,} bp" if min(lengths) != max(lengths) else f"{lengths[0]:,} bp"
    stat_cards([
        ("🐾", T["stat_species"], str(n)),
        ("🎯", T["stat_avg"], f"{off_diagonal.mean():.1f}%"),
        ("📏", T["stat_length"], length_value),
    ])

    masked = identity_df.to_numpy(copy=True)
    np.fill_diagonal(masked, -1)
    best_i, best_j = (int(i) for i in np.unravel_index(np.argmax(masked), masked.shape))
    st.markdown(
        f'<div class="nd5-closest">{html.escape(T["closest_pair"])}: '
        f'<b>{html.escape(display_name(names[best_i]))}</b> ↔ <b>{html.escape(display_name(names[best_j]))}</b> '
        f'({masked[best_i, best_j]:.2f}%)</div>',
        unsafe_allow_html=True,
    )

    tab_similarity, tab_tree, tab_sequences = st.tabs([T["tab_similarity"], T["tab_tree"], T["tab_sequences"]])

    # ----- similarity tab -----
    with tab_similarity:
        st.markdown(f"#### {T['identity']}")
        view = st.radio(
            T["view_label"], [T["view_list"], T["view_table"]],
            index=0 if IS_PHONE else 1, horizontal=True,
            key=f"similarity_view_{language}",
        )

        if view == T["view_list"]:
            # --- list view: one species vs all others, big and sorted ---
            default_focus = "Human (Homo sapiens)" if "Human (Homo sapiens)" in names else names[0]
            focus = st.selectbox(T["compare_against"], names, index=names.index(default_focus),
                                 format_func=display_name, key="focus_species")
            others = identity_df.loc[focus].drop(focus).sort_values(ascending=False)
            low = max(0.0, np.floor(others.min()) - 5)
            rows = []
            for rank, (other, score) in enumerate(others.items(), start=1):
                fill, _ = heatmap_cell_colors(score)
                width = max(4.0, (score - low) / (100 - low) * 100)
                rows.append(
                    f'<div class="nd5-rank-row"><div class="nd5-rank-top">'
                    f'<span class="nd5-rank-name"><span class="nd5-rank-num">{rank}</span>{html.escape(display_name(other))}</span>'
                    f'<b class="nd5-rank-score" style="color:{fill};">{score:.1f}%</b></div>'
                    f'<div class="nd5-rank-track"><div class="nd5-rank-bar" style="width:{width:.1f}%;background:{fill};"></div></div></div>'
                )
            st.caption(T["list_caption"])
            st.markdown(f'<div class="nd5-rank">{"".join(rows)}</div>', unsafe_allow_html=True)
        else:
            # --- table view: real HTML table, swipe sideways on phones ---
            header = "".join(f"<th>{k}</th>" for k in range(1, n + 1))
            body = []
            for i, row_name in enumerate(names):
                cells = []
                for j in range(n):
                    value = identity_df.iat[i, j]
                    fill, ink = heatmap_cell_colors(value)
                    cells.append(f'<td style="background:{fill};color:{ink};">{value:.1f}</td>')
                body.append(
                    f'<tr><th class="nd5-hm-name"><b class="nd5-hm-idx">{i + 1}</b>'
                    f'{html.escape(display_name(row_name))}</th>{"".join(cells)}</tr>'
                )
            st.caption(T["table_hint"])
            st.markdown(
                f'<div class="nd5-hm-wrap"><table class="nd5-hm"><thead><tr><th class="nd5-hm-name"></th>{header}</tr></thead>'
                f'<tbody>{"".join(body)}</tbody></table></div>',
                unsafe_allow_html=True,
            )

        band_labels = [f"< {HEATMAP_BOUNDS[1]}"] + [
            f"{lo}–{hi}" for lo, hi in zip(HEATMAP_BOUNDS[1:-2], HEATMAP_BOUNDS[2:-1])
        ] + [f"≥ {HEATMAP_BOUNDS[-2]}"]
        legend = "".join(
            f'<span class="nd5-legend-item"><span class="nd5-swatch" style="background:{color}"></span>{label}%</span>'
            for color, label in zip(HEATMAP_COLORS, band_labels)
        )
        st.markdown(f'<div class="nd5-legend"><b>{html.escape(T["legend_title"])}</b>{legend}</div>', unsafe_allow_html=True)
        st.download_button(T["download_heatmap"], data=heatmap_png(identity_df, [display_name(x) for x in names], T["identity"]),
                           file_name="ND5_similarity_matrix.png", mime="image/png")

        # pairwise detail
        st.markdown(f"#### {T['pair_title']}")
        st.caption(T["pair_caption"])
        col_a, col_b = st.columns(2)
        with col_a:
            species_a = st.selectbox(T["species_a"], names, index=best_i, format_func=display_name, key="pair_a")
        with col_b:
            species_b = st.selectbox(T["species_b"], names, index=best_j, format_func=display_name, key="pair_b")

        if species_a == species_b:
            st.info(T["pick_different"])
        else:
            score = identity_df.loc[species_a, species_b]
            color, level = similarity_level(score)
            st.markdown(f"""
            <div class="nd5-pair">
              <div class="nd5-pair-names">{html.escape(display_name(species_a))} ↔ {html.escape(display_name(species_b))}</div>
              <div class="nd5-pair-score">{score:.2f}%</div>
              <b class="nd5-badge" style="background:{color}22;border:1px solid {color};color:{color};">{html.escape(T[f"level_{level}"])}</b>
              <div class="nd5-pair-desc">{html.escape(T[f"level_{level}_desc"])}</div>
            </div>
            """, unsafe_allow_html=True)

    # ----- tree tab -----
    with tab_tree:
        st.markdown(f"#### {T['phylo_tree']}")
        tree = deepcopy(comparison["tree"])
        if tree is None:
            st.info(T["no_tree"])
        else:
            st.caption(T["tree_description"])
            for terminal in tree.get_terminals():
                terminal.name = display_name(terminal.name)

            branch_lengths = [c.branch_length for c in tree.find_clades() if c.branch_length]
            if branch_lengths:
                longest = max(branch_lengths)
                for clade in tree.find_clades():
                    if clade.branch_length:
                        clade.branch_length /= longest

            leaves = len(tree.get_terminals())
            # Narrower figure on phones = bigger labels after the image is scaled to the screen.
            fig_width = 5.5 if IS_PHONE else 10
            fig = plt.figure(figsize=(fig_width, max(5, min(20, leaves * 0.45))), facecolor=C["SURFACE"])
            ax = fig.add_subplot(111)
            ax.set_facecolor(C["SURFACE"])
            Phylo.draw(tree, axes=ax, do_show=False, show_confidence=False,
                       label_func=lambda clade: clade.name or "")

            label_size = 11 if IS_PHONE else max(8, min(13, int(16 - leaves * 0.2)))
            for text in ax.texts:
                text.set_fontproperties(font_prop)
                text.set_fontsize(label_size)
                text.set_color(C["TEXT"])
            for collection in ax.collections:
                if isinstance(collection, LineCollection):
                    collection.set_color(C["BRANCH"])
                    collection.set_linewidth(2.4)

            ax.margins(x=0.0, y=0.08)
            ax.set_xlim(left=-0.04, right=ax.get_xlim()[1] + 0.02)
            ax.set_xlabel(T["branch_axis"], color=C["MUTED"], fontproperties=font_prop, labelpad=10, fontsize=9)
            ax.set_ylabel(T["taxa_axis"], color=C["MUTED"], fontproperties=font_prop, labelpad=10, fontsize=9)
            ax.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
            for spine in ax.spines.values():
                spine.set_visible(False)
            fig.tight_layout()

            st.pyplot(fig, width="stretch")
            with st.expander("ℹ️ " + T["branch_axis"]):
                st.caption(T["branch_length_note"])

            buffer = BytesIO()
            fig.savefig(buffer, format="png", dpi=300, bbox_inches="tight", facecolor=fig.get_facecolor())
            plt.close(fig)
            st.download_button(T["download_tree"], data=buffer.getvalue(),
                               file_name="ND5_phylogenetic_tree.png", mime="image/png")

    # ----- sequences tab -----
    with tab_sequences:
        rows = "".join(
            f"<tr><td>{html.escape(display_name(name))}</td>"
            f"<td>{html.escape(comparison['accessions'][name])}</td>"
            f"<td class='num'>{len(seq):,}</td>"
            f"<td class='num'>{gc_content(seq):.1f}</td></tr>"
            for name, seq in seqs.items()
        )
        st.markdown(
            f"<table class='nd5-table'><thead><tr><th>{T['col_species']}</th><th>{T['col_accession']}</th>"
            f"<th style='text-align:right'>{T['col_length']}</th><th style='text-align:right'>{T['col_gc']}</th>"
            f"</tr></thead><tbody>{rows}</tbody></table>",
            unsafe_allow_html=True,
        )
        with st.expander(T["preview"]):
            for name, seq in seqs.items():
                st.markdown(f"**{display_name(name)}**")
                st.code(seq[:120] + ("..." if len(seq) > 120 else ""), language=None)
        st.download_button(T["download_nd5"], data=build_fasta(seqs, comparison["accessions"]),
                           file_name="nd5_sequences.fasta", mime="text/x-fasta")

st.markdown(f'<div class="nd5-footer">{html.escape(T["footer"])}</div>', unsafe_allow_html=True)

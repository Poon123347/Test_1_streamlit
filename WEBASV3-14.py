import html
import matplotlib
matplotlib.use("Agg")
import re
import time
import streamlit as st
import pandas as pd
from Bio import Entrez, SeqIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
import matplotlib.pyplot as plt
from io import BytesIO
from Bio.Align import PairwiseAligner
from Bio.SeqRecord import SeqRecord
from copy import deepcopy
from matplotlib.collections import LineCollection
plt.rcParams["toolbar"] = "None"
from matplotlib import font_manager, rcParams
import os
import numpy as np
import matplotlib.colors as mcolors
from urllib.error import HTTPError, URLError

FONT_PATH = os.path.abspath("fonts/NotoSansThai-Regular.ttf")

if not os.path.exists(FONT_PATH):
    raise FileNotFoundError(f"Font not found: {FONT_PATH}")

font_manager.fontManager.addfont(FONT_PATH)
font_prop = font_manager.FontProperties(fname=FONT_PATH)

rcParams["font.family"] = font_prop.get_name()
rcParams["axes.unicode_minus"] = False

# ========== PAGE CONFIG ==========
st.set_page_config(
    page_title="ตัวสำรวจสายวิวัฒนาการ ND5",
    page_icon="🧬",
    layout="centered",
    initial_sidebar_state="expanded"  # 👈 IMPORTANT
)

language = st.sidebar.selectbox("Language/ภาษา", ["English", "ภาษาไทย"], index=1)

DARK = {
    "BG": "#0d1117",
    "TEXT": "#e6edf3",
    "TEXT_MUTED": "#9ca3af",
    "SIDEBAR_BG": "#161b22",
    "PANEL_BG": "#11161d",
    "BORDER": "#30363d",
    "CODE_BG": "#0b0f14",
    "CODE_TEXT": "#d1d7e0",
    "BTN_BG": "#238636",
    "BTN_TEXT": "#ffffff",
    "TREE_BORDER_BG" : "#9ca3af",
}

THEME = DARK 
cmap = plt.get_cmap("Greens")

st.markdown(f"""
<style>

/* ================== THEME VARIABLES ================== */
:root {{
    --bg: {THEME["BG"]};
    --text: #e5e7eb;
    --text-muted: {THEME["TEXT_MUTED"]};
    --sidebar-bg: {THEME["SIDEBAR_BG"]};
    --panel-bg: #1e293b;
    --border: {THEME["BORDER"]};
    --btn-bg: {THEME["BTN_BG"]};
    --btn-text: {THEME["BTN_TEXT"]};
    --code-bg: {THEME["CODE_BG"]};
    --code-text: {THEME["CODE_TEXT"]};
}}

/* ================== GLOBAL ================== */
.stApp {{
    background-color: #0f172a !important;
    color: var(--text) !important;
    padding-top: 0 !important;
}}

html, body, div, span, p, label,
h1, h2, h3, h4, h5, h6 {{
    color: var(--text) !important;
}}

header[data-testid="stHeader"] {{
    display: block !important;
    background: #0f172a !important; 
}}

/* ================== BUTTONS ================== */
.stButton button,
.stDownloadButton button {{
    background-color: var(--btn-bg) !important;
    color: var(--btn-text) !important;
    border-radius: 12px !important;
    padding: 0.45rem 1.2rem !important;
    border: none !important;
}}

div[data-testid="stButton"] > button {{
    width: 100% !important;
    min-width: 160px !important;
    box-sizing: border-box !important;
}}

.stDownloadButton svg {{
    fill: var(--btn-text) !important;
}}

/* ================== EXPANDER ================== */
div[data-testid="stExpander"] > details > summary {{
    background-color: var(--panel-bg) !important;
    border: 1px solid var(--border) !important;
    border-radius: 12px !important;
    padding: 12px !important;
}}

div[data-testid="stExpander"] > details > div[role="region"] {{
    background-color: var(--panel-bg) !important;
    border: 1px solid var(--border) !important;
    border-top: none !important;
    border-radius: 0 0 12px 12px !important;
    padding: 16px !important;
}}

/* ================== SELECT ================== */
div[data-baseweb="select"] > div {{
    background-color: var(--panel-bg) !important;
    border: 1px solid var(--border) !important;
    min-height: 48px !important;
    padding: 4px 8px !important;
}}

div[data-baseweb="select"] span,
div[data-baseweb="select"] input {{
    color: var(--text) !important;
}}

li[role="option"] {{
    background-color: var(--panel-bg) !important;
    color: var(--text) !important;
}}

/* ================== METRICS ================== */
div[data-testid="stMetricLabel"],
div[data-testid="stMetricValue"] {{
    color: var(--text) !important;
}}

/* ================== CODE ================== */
pre, code {{
    background-color: var(--code-bg) !important;
    color: var(--code-text) !important;
    border-radius: 10px !important;
}}

/* ================== SVG ================== */
svg text,
svg tspan {{
    fill: var(--text) !important;
}}

/* ================== ARROWS / ICONS ================== */
div[data-testid="stExpander"] summary svg {{
    fill: var(--text) !important;
}}
div[data-baseweb="select"] svg {{
    fill: var(--text) !important;
}}

/* ================== TYPOGRAPHY / SPACING ================== */
.stApp > div {{
    padding-left: 1rem !important;
    padding-right: 1rem !important;
}}
div[data-testid="stMetricValue"] {{
    font-size: 20px !important;
    font-weight: 500 !important;
    letter-spacing: -0.3px !important;
}}
div[data-testid="stMetricLabel"] {{
    font-size: 11px !important;
    text-transform: uppercase !important;
    letter-spacing: 0.05em !important;
    color: {THEME["TEXT_MUTED"]} !important;
}}
div[data-testid="stTabs"] button {{
    font-size: 13px !important;
    font-weight: 500 !important;
    letter-spacing: 0.01em !important;
}}
h1, h2, h3 {{
    letter-spacing: -0.4px !important;
    font-weight: 500 !important;
}}

""", unsafe_allow_html=True)

# ========== NCBI CONFIG ==========
Entrez.email = "poonthakorn@gmail.com"

ND5_FEATURE_TYPES = {"CDS", "gene", "misc_feature", "region", "exon", "mat_peptide"}
ND5_GENE_ALIASES = {
    "nd5",
    "nad5",
    "mt-nd5",
    "mtnd5",
    "nadh5",
    "nadh dehydrogenase subunit 5",
    "nad dehydrogenase subunit 5",
    "nad5 gene",
}


def _normalize_label_value(value):
    return " ".join(re.sub(r"[^a-z0-9]+", " ", (value or "").lower()).split())


def _normalized_species_key(name):
    cleaned = re.sub(r"\s+", " ", (name or "").strip())
    cleaned = re.sub(r"\s*\([^)]*\)\s*$", "", cleaned)
    parts = cleaned.split()
    if len(parts) >= 2:
        return " ".join(parts[:2]).casefold()
    return cleaned.casefold()


def build_species_search_term(species_name):
    base_name = normalize_search_query(species_name)
    if not base_name:
        return ""

    exact_name = resolve_taxonomy_species_name(base_name)
    if not exact_name:
        exact_name = base_name

    nd5_search_terms = [
        '"ND5"[Gene]',
        '"NADH dehydrogenase subunit 5"[Gene]',
        '"NAD5"[Gene]',
        '"ND5"[Title]',
        '"NADH dehydrogenase subunit 5"[Title]',
    ]
    gene_clause = " OR ".join(nd5_search_terms)
    return f'"{exact_name}"[Organism] AND mitochondrion[filter] AND ({gene_clause})'


def normalize_ncbi_identifier(value):
    text = (value or "").strip()
    if not text:
        return ""

    lowered = text.lower()
    if "ncbi.nlm.nih.gov/gene/" in lowered:
        suffix = text.split("/gene/", 1)[1]
        return suffix.split("/", 1)[0].strip()
    if "ncbi.nlm.nih.gov/nuccore/" in lowered:
        suffix = text.split("/nuccore/", 1)[1]
        return suffix.split("/", 1)[0].strip()
    if "ncbi.nlm.nih.gov/" in lowered and "/gene/" not in lowered:
        return ""

    return text


def is_valid_ncbi_nucleotide_accession(value):
    accession = normalize_ncbi_identifier(value)
    if not accession:
        return False
    if re.fullmatch(r"\d+", accession):
        return False
    return bool(re.fullmatch(r"(?i)[A-Z]{1,2}_\d+(?:\.\d+)?", accession))


def normalize_search_query(search_query):
    if search_query is None:
        return ""

    query = re.sub(r"\s+", " ", str(search_query).strip().replace('"', " "))
    if not query:
        return ""

    normalized_identifier = normalize_ncbi_identifier(query)
    if normalized_identifier and normalized_identifier != query:
        query = normalized_identifier
    if "ncbi.nlm.nih.gov/gene/" in query.lower() or re.fullmatch(r"\d+", query):
        return ""

    match = re.search(r"\(([^()]+)\)", query)
    if match:
        candidate = match.group(1).strip()
        if candidate and re.search(r"[A-Za-z]", candidate):
            query = candidate

    query = re.sub(r"\s*\([^)]*\)\s*$", "", query).strip()
    if not query:
        return ""

    if "THAI_SPECIES_SEARCH_NAMES" in globals():
        thai_match = THAI_SPECIES_SEARCH_NAMES.get(query.casefold())
        if thai_match:
            return thai_match

    return query


def _extract_taxonomy_matches(query):
    normalized = normalize_search_query(query)
    if not normalized:
        return []

    terms = [
        f'"{normalized}"[Scientific Name]',
        f'"{normalized}"[Common Name]',
        f'"{normalized}"[All Names]',
        f'"{normalized}"[Organism]'
    ]

    matches = []
    for term in terms:
        try:
            with Entrez.esearch(db="taxonomy", term=term, retmax=20) as handle:
                ids = Entrez.read(handle).get("IdList", [])
        except (HTTPError, URLError, OSError, ValueError, RuntimeError):
            continue

        if not ids:
            continue

        try:
            with Entrez.efetch(db="taxonomy", id=",".join(ids), retmode="xml") as handle:
                taxa = Entrez.read(handle)
        except (HTTPError, URLError, OSError, ValueError, RuntimeError):
            continue

        for taxon in taxa:
            scientific_name = (taxon.get("ScientificName") or "").strip()
            common_name = (taxon.get("CommonName") or "").strip()
            other_names = taxon.get("OtherNames", {})
            if isinstance(other_names, dict):
                common_candidates = other_names.get("CommonName", [])
                if isinstance(common_candidates, str):
                    common_candidates = [common_candidates]

                common_name = next(
                    (name.strip() for name in common_candidates if name and str(name).strip()),
                    "",
                )

                if not common_name:
                    common_name = (other_names.get("GenbankCommonName") or "").strip()
            matches.append({
                "scientific_name": scientific_name,
                "common_name": common_name,
                "taxon_id": str(taxon.get("TaxId", "")),
                "raw_query": normalized,
            })

    return matches


def resolve_taxonomy_species_name(query):
    normalized = normalize_search_query(query)
    if not normalized:
        return ""

    matches = _extract_taxonomy_matches(normalized)
    if not matches:
        return normalized

    scored = []
    for match in matches:
        scientific = match["scientific_name"].casefold()
        common = (match["common_name"] or "").casefold()
        raw = normalized.casefold()
        score = 0
        if scientific == raw:
            score += 100
        elif scientific.startswith(raw):
            score += 40
        if common == raw:
            score += 70
        elif common.startswith(raw):
            score += 30
        scored.append((score, match))

    best_score, best = max(scored, key=lambda item: item[0]) if scored else (0, None)
    if not best or best_score == 0:
        return normalized

    return best.get("scientific_name") or normalized


def resolve_taxonomy_common_name(scientific_name):
    normalized = normalize_search_query(scientific_name)
    if not normalized:
        return ""

    for match in _extract_taxonomy_matches(normalized):
        if (match.get("scientific_name") or "").casefold() != normalized.casefold():
            continue

        common_name = (match.get("common_name") or "").strip()
        if common_name and common_name.casefold() != normalized.casefold():
            return common_name

    return ""


def build_species_label(scientific_name, common_name=None):
    scientific_name = (scientific_name or "").strip()
    if not scientific_name:
        return (common_name or "").strip()

    preferred_common = (common_name or "").strip()
    if not preferred_common:
        preferred_common = resolve_taxonomy_common_name(scientific_name)

    if not preferred_common or preferred_common.casefold() == scientific_name.casefold():
        return scientific_name

    preferred_common = preferred_common[0].upper() + preferred_common[1:]
    return f"{preferred_common} ({scientific_name})"


def start_ncbi_species_search():
    st.session_state["ncbi_species_search_loading"] = True


def select_all_species():
    for species_name in species_accessions:
        st.session_state[f"chk_{species_name}"] = True


def feature_is_nd5(feature):
    return bool(feature) and feature.type in ND5_FEATURE_TYPES and (
        any(_normalize_label_value(v) in ND5_GENE_ALIASES for v in feature.qualifiers.get("gene", []))
        or any(_normalize_label_value(v) in ND5_GENE_ALIASES for v in feature.qualifiers.get("product", []))
        or any(_normalize_label_value(v) in ND5_GENE_ALIASES for v in feature.qualifiers.get("note", []))
        or any(_normalize_label_value(v) in ND5_GENE_ALIASES for v in feature.qualifiers.get("label", []))
    )


def find_nd5_feature(record):
    if record is None:
        return None

    for feature_type in ("CDS", "gene", "misc_feature", "region", "exon", "mat_peptide"):
        for feature in record.features:
            if feature.type != feature_type:
                continue
            if not feature_is_nd5(feature):
                continue
            return feature
    return None


def score_nd5_candidate(record, feature, sequence):
    if sequence is None:
        return 0

    score = 0
    if feature.type == "CDS":
        score += 50
    elif feature.type == "gene":
        score += 25

    description = (record.description or "").lower()
    if "complete" in description and "mitochond" in description:
        score += 30
    elif "mitochond" in description:
        score += 15

    if record.id.startswith("NC_"):
        score += 10

    seq_len = len(str(sequence))
    if 1200 <= seq_len <= 2400:
        score += 20

    return score

#science names thingy
GENUS_COMMON_NAMES = {
    "papio": "Baboon",
    "macaca": "Macaque",
    "mandrillus": "Mandrill",
    "theropithecus": "Gelada",
    "cercocebus": "Mangabey",
    "lophocebus": "Mangabey",
    "rungwecebus": "Mangabey",
    "cercopithecus": "Guenon",
    "chlorocebus": "Vervet monkey",
    "colobus": "Colobus monkey",
    "piliocolobus": "Red colobus",
    "trachypithecus": "Langur",
    "presbytis": "Leaf monkey",
    "semnopithecus": "Langur",
    "pygathrix": "Douc langur",
    "rhinopithecus": "Snub-nosed monkey",
    "hylobates": "Gibbon",
    "nomascus": "Crested gibbon",
    "cebus": "Capuchin",
    "sapajus": "Capuchin",
    "saimiri": "Squirrel monkey",
    "alouatta": "Howler monkey",
    "ateles": "Spider monkey",
    "callithrix": "Marmoset",
    "saguinus": "Tamarin",
    "aotus": "Owl monkey",
    "polyprion": "Wreckfish",
    "acanthistius": "Wirrah",
    "liparis": "Snailfish",
    "careproctus": "Snailfish",
    "oreochromis": "Tilapia",
    "coptodon": "Tilapia",
    "astatotilapia": "Cichlid",
    "oncorhynchus": "Pacific salmon",
    "squalidus": "Gudgeon",
    
}
SPECIES_COMMON_OVERRIDES = {
    "polyprion oxygeneios": "Hapuku",
    "polyprion americanus": "Wreckfish",
    "acanthistius patachonicus": "Patagonian grouper",
    "acanthistius pardalotus": "Leopard wirrah",
}
def find_fallback_common_name(scientific_name):
    override = SPECIES_COMMON_OVERRIDES.get(scientific_name.casefold())
    if override:
        return override
    parts = scientific_name.split()

    # 1) Subspecies -> try the parent species (e.g. "Papio hamadryas")
    if len(parts) > 2:
        time.sleep(0.35)
        species_level = " ".join(parts[:2])
        common = resolve_taxonomy_common_name(species_level)
        if common:
            return common[0].upper() + common[1:]

    # 2) Fall back to a genus-level name
    if parts:
        genus_name = GENUS_COMMON_NAMES.get(parts[0].casefold())
        if genus_name:
            return genus_name

    # 3) Nothing found: keep the scientific name rather than invent one
    return scientific_name


@st.cache_data(ttl=3600, show_spinner=False)
def search_nd5_species(search_query):
    query = normalize_search_query(search_query)
    if not query:
        return []

    resolved_organism = resolve_taxonomy_species_name(query)
    if not resolved_organism:
        resolved_organism = query
    if (
        re.search(r"[\u0E00-\u0E7F]", query)
        and resolved_organism.casefold() == query.casefold()
    ):
        return []

    term = build_species_search_term(resolved_organism)
    if not term:
        term = f'"{resolved_organism}"[Organism] AND mitochondrion[filter]'

    try:
        with Entrez.esearch(
            db="nucleotide",
            term=term,
            retmax=100,
            sort="relevance",
        ) as search_handle:
            identifiers = Entrez.read(search_handle).get("IdList", [])
    except (HTTPError, URLError, OSError, ValueError, RuntimeError):
        return []

    if not identifiers:
        return []

    candidate_records = []
    best_by_species = {}

    try:
        with Entrez.efetch(
            db="nucleotide",
            id=",".join(identifiers),
            rettype="gb",
            retmode="text",
        ) as genbank_handle:
            for record in SeqIO.parse(genbank_handle, "genbank"):
                nd5_feature = find_nd5_feature(record)
                if nd5_feature is None:
                    continue

                sequence = nd5_feature.extract(record.seq)
                if sequence is None or len(sequence) < 1000:
                    continue

                seq_text = str(sequence).upper()
                if not seq_text or not re.fullmatch(r"[ACGTN]+", re.sub(r"\s+", "", seq_text)):
                    continue

                scientific_name = record.annotations.get("organism", "").strip()
                if not scientific_name:
                    continue

                source_features = [
                    feature for feature in record.features if feature.type == "source"
                ]
                source_qualifiers = source_features[0].qualifiers if source_features else {}
                source_common_name = source_qualifiers.get("common", [""])[0].strip()
                taxon_id = next(
                    (
                        reference.partition(":")[2]
                        for reference in source_qualifiers.get("db_xref", [])
                        if reference.startswith("taxon:")
                    ),
                    "",
                )

                record_status = "complete mitochondrial genome" if "complete" in (record.description or "").lower() else "mitochondrial record"
                nd5_start = int(nd5_feature.location.start) + 1 if hasattr(nd5_feature.location, "start") else None
                nd5_end = int(nd5_feature.location.end) if hasattr(nd5_feature.location, "end") else None
                candidate = {
                    "scientific_name": scientific_name,
                    "accession": record.id,
                    "source_common_name": source_common_name,
                    "taxon_id": taxon_id,
                    "record_status": record_status,
                    "sequence": sequence,
                    "nd5_length": len(sequence),
                    "nd5_start": nd5_start,
                    "nd5_end": nd5_end,
                    "feature_type": nd5_feature.type,
                    "score": score_nd5_candidate(record, nd5_feature, sequence),
                }
                candidate_records.append(candidate)
    except (ValueError, OSError, HTTPError, URLError, RuntimeError):
        return []

    if not candidate_records:
        return []

    for candidate in candidate_records:
        species_key = _normalized_species_key(candidate["scientific_name"])
        current = best_by_species.get(species_key)
        if current is None or candidate["score"] > current["score"]:
            best_by_species[species_key] = candidate

    ranked_candidates = sorted(
        best_by_species.values(),
        key=lambda candidate: (candidate["score"], candidate["nd5_length"]),
        reverse=True,
    )

    taxonomy_common_names = {}
    taxon_ids = list(dict.fromkeys(candidate["taxon_id"] for candidate in ranked_candidates if candidate["taxon_id"]))
    if taxon_ids:
        try:
            with Entrez.efetch(
                db="taxonomy",
                id=",".join(taxon_ids),
                retmode="xml",
            ) as taxonomy_handle:
                for taxon in Entrez.read(taxonomy_handle):
                    other_names = taxon.get("OtherNames", {})
                    common_names = other_names.get("CommonName", [])
                    if isinstance(common_names, str):
                        taxonomy_common_name = common_names
                    else:
                        taxonomy_common_name = next(
                            (name for name in common_names if name),
                            other_names.get("GenbankCommonName", ""),
                        )
                    if not taxonomy_common_name:
                        taxonomy_common_name = other_names.get("GenbankCommonName", "")
                    if taxonomy_common_name:
                        taxonomy_common_names[str(taxon["TaxId"])] = taxonomy_common_name
        except (HTTPError, URLError, OSError, ValueError, RuntimeError):
            taxonomy_common_names = {}

    results = []
    for candidate in ranked_candidates:
        scientific_name = candidate["scientific_name"]
        common_name = candidate["source_common_name"] or taxonomy_common_names.get(candidate["taxon_id"], "")
        used_fallback = False
        if not common_name or common_name.casefold() == scientific_name.casefold():
            common_name = find_fallback_common_name(scientific_name)
            used_fallback = True

        for known_species_name in species_accessions:
            match = re.search(r"\(([^()]*)\)\s*$", known_species_name)
            if not match:
                continue
            known_scientific_name = match.group(1).strip()
            if scientific_name.casefold() == known_scientific_name.casefold():
                common_name = get_short_species_name(known_species_name)
                used_fallback = False
                break

        if not common_name:
            common_name = scientific_name
        common_name = common_name[0].upper() + common_name[1:]

        results.append({
            "common_name": common_name,
            "scientific_name": scientific_name,
            "accession": candidate["accession"],
            "record_status": candidate["record_status"],
            "nd5_length": candidate["nd5_length"],
            "nd5_start": candidate["nd5_start"],
            "nd5_end": candidate["nd5_end"],
            "feature_type": candidate["feature_type"],
            "is_fallback_name": used_fallback,
        })

    exact_matches = [
        result
        for result in results
        if (
            result["common_name"].casefold() == query.casefold()
            and not result["is_fallback_name"]
        )
        or result["scientific_name"].casefold() == resolved_organism.casefold()
    ]
    if exact_matches:
        return exact_matches[:1]

    return results

species_accessions = {
    "Human (Homo sapiens)": "NC_012920.1",
    "Neanderthal (Homo neanderthalensis)": "NC_011137.1",
    "Denisovan (Homo sp. Denisova)": "NC_013993.1",

    # === Great Apes ===
    "Chimpanzee (Pan troglodytes)": "NC_001643.1",
    "Bonobo (Pan paniscus)": "NC_001644.1",
    "Western Gorilla (Gorilla gorilla)": "NC_011120.1",
    "Eastern Gorilla (Gorilla beringei)": "NC_037853.1", 
    "Bornean Orangutan (Pongo pygmaeus)": "NC_001646.1",
    "Sumatran Orangutan (Pongo abelii)": "NC_002083.1",

    # === Lesser Apes ===
    "Common Gibbon (Hylobates lar)": "NC_002082.1",

    # === Old World Monkeys ===
    "Rhesus Macaque (Macaca mulatta)": "NC_005943.1",
    "Barbary Macaque (Macaca sylvanus)": "NC_002764.1",
    "Black-and-White Colobus Monkeys (Colobus guereza)": "NC_006901.1",
    "Green Monkey (Chlorocebus sabaeus)": "NC_008066.1",
    "Proboscis Monkey (Nasalis larvatus)": "NC_008216.1",
    
}

if "custom_species_accessions" not in st.session_state:
    st.session_state["custom_species_accessions"] = {}
species_accessions.update(st.session_state["custom_species_accessions"])


def get_short_species_name(species_full_label):
    """Remove a trailing parenthesized scientific name, if present."""
    return re.sub(r"\s*\([^)]*\)\s*$", "", species_full_label).strip()


def make_unique_short_name(full_name, existing_names):
    short_name = get_short_species_name(full_name)
    if short_name not in existing_names:
        return short_name
    if full_name not in existing_names:
        return full_name
    accession = species_accessions.get(full_name, "custom")
    return f"{full_name} [{accession}]"

PRIMATE_TAXON_PREFIXES = (
    "homo",
    "pan",
    "gorilla",
    "pongo",
    "hylobates",
    "macaca",
    "chlorocebus",
    "nasalis",
    "colobus",
)


def is_valid_primate_comparison_species(scientific_name):
    scientific_name = (scientific_name or "").strip()
    if not scientific_name:
        return False

    normalized = _normalized_species_key(scientific_name)
    return any(
        normalized == prefix or normalized.startswith(f"{prefix} ")
        for prefix in PRIMATE_TAXON_PREFIXES
    )


def is_tree_eligible_species(species_label):
    label = (species_label or "").strip()
    if not label:
        return False

    scientific_match = re.search(r"\(([^()]+)\)\s*$", label)
    if scientific_match:
        candidate = scientific_match.group(1)
        return is_valid_primate_comparison_species(candidate)

    return is_valid_primate_comparison_species(label)


SPECIES_TH = {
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
    #extra animals    
    "Monkey" : "ลิง",
    "Baboon": "ลิงบาบูน",
    "Doguera baboon": "ลิงบาบูนโดเกรา",
    "Gray-shanked douc": "ค่างห้าสีขาเทา",
    "Arunachal macaque": "ลิงมาแคคอรุณาจัล",
    "Indochinese lutung": "ค่างลูตุงอินโดจีน",
    "Highland mangabey": "ลิงแมงกาเบย์ที่ราบสูง",
    # === Old World monkeys (Africa) ===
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

    # === Old World monkeys (Asia) ===
    "Crab-eating Macaque": "ลิงแสม",
    "Pig-tailed Macaque": "ลิงกัง",
    "Stump-tailed Macaque": "ลิงเสน",
    "Japanese Macaque": "ลิงมาแคคญี่ปุ่น",
    "Golden Snub-nosed Monkey": "ลิงจมูกเชิดสีทอง",
    "Douc Langur": "ค่างห้าสี",
    "Dusky Leaf Monkey": "ค่างแว่น",

    # === Lesser apes (extra) ===
    "White-handed Gibbon": "ชะนีมือขาว",

    # === New World monkeys ===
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

    # === Prosimians (not true monkeys, but often grouped with them) ===
    "Ring-tailed Lemur": "ลีเมอร์หางวง",
    "Slow Loris": "ลิงลม",
    "Tarsier": "ตาร์เซียร์",

    # === Random animals === #
    "Gudgeon": "ปลากัด",
    "cichlid" : "ปลาหมอสี",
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
    "Fish" : "ปลา",
    "Blue whale": "วาฬสีน้ำเงิน",
    "Whale": "วาฬ",
    "Humpback whale": "วาฬหลังค่อม",
    "Sperm whale": "วาฬหัวทุย",
    "Orca": "วาฬเพชฌฆาต",
    "Beluga whale": "วาฬเบลูก้า",
    "Sea lion": "สิงโตทะเล",
    "Walrus": "วอลรัส",
    "Sea horse": "ม้าน้ำ",
    "Bluefin tuna": "ปลาทูน่าครีบน้ำเงิน",
    "Yellowfin tuna": "ปลาทูน่าครีบเหลือง",
    "Shark" : "ฉลาม",
    "White shark": "ฉลามขาว",
    "Whale shark": "ฉลามวาฬ",
    "Hammerhead shark": "ฉลามหัวค้อน",
    "Tiger shark": "ฉลามเสือ",
    "Dog": "สุนัข",
    "Cat": "แมว",
    "Horse": "ม้า",
    "Pig" : "หมู",
    "Cow": "วัว",
    "Snake" : "งู",
    "Lizard" : "จิ้งจก",
    "Tiger" : "เสือ",
    "Amoy tiger" : "เสือโคร่งจีนใต้",
    "Catfish": "ปลาดุก",
    "Crab": "ปู",
    "Shrimp": "กุ้ง",
    "Squid": "หมึก",
    "Tuna": "ปลาทูน่า",
    "Gray wolf": "หมาป่าสีเทา",
    "Red fox": "สุนัขจิ้งจอกแดง",
    "Wild boar": "หมูป่า",
    "Goat": "แพะ",
    "Sheep": "แกะ",
    "Donkey": "ลา",
    "Rabbit": "กระต่าย",
    "European rabbit": "กระต่ายยุโรป",
    "Rat" : "หนูท่อ",
    "Brown rat": "หนูสีน้ำตาล",
    "Mouse" : "หนู",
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
    "African elephant": "ช้างแอฟริกา",
    "Asian elephant": "ช้างเอเชีย",
    "White rhinoceros": "แรดขาว",
    "Black rhinoceros": "แรดดำ",
    "Plains zebra": "ม้าลายทุ่ง",
    "Common hippopotamus": "ฮิปโปโปเตมัส",
    "Wild horse": "ม้าป่า",
    "Arctic fox": "สุนัขจิ้งจอกอาร์กติก",
    "Polar bear": "หมีขั้วโลก",
    "Brown bear": "หมีสีน้ำตาล",
    "American black bear": "หมีดำอเมริกัน",
    "Giant panda": "แพนด้ายักษ์",
    "Red panda": "แพนด้าแดง",
    "Chicken": "ไก่",
    "Wild turkey": "ไก่งวงป่า",
    "Common ostrich": "นกกระจอกเทศ",
    "Emperor penguin": "เพนกวินจักรพรรดิ",
    "Bald eagle": "นกอินทรีหัวขาว",
    "Golden eagle": "นกอินทรีทอง",
    "Owl" : "นกฮูก",
    "Barn owl": "นกแสก",
    "Raven": "อีกา / กา",
    "Pigeon": "นกพิราบ",
    "Turtle": "เต่า",
    "Turtose": "เต่าบก",
    "Sea turtle": "เต่าทะเล",
    "Loggerhead sea turtle": "เต่าหัวฆ้อน",
    "Crocodile": "จระเข้",
    "Komodo dragon": "มังกรโคโมโด",
    "Green iguana": "อีกัวนาเขียว",
    "Toad": "คางคก",
    "Axolotl": "แอกโซลอเติล",
    "Atlantic salmon": "ปลาแซลมอนแอตแลนติก",
    "Carp": "ปลาคาร์ป",
    "Clownfish": "ปลาการ์ตูน",
    "Fin whale": "วาฬฟิน",
    "Bottlenose dolphin": "โลมาปากขวด",
    "Harbor seal": "แมวน้ำท่าเรือ",
    "Sea otter": "นากทะเล",
    "Octopus": "หมึกยักษ์/หมึกสาย",
    "Colossal squid": "หมึกโคลอสซัล",
    "Cuttlefish": "หมึกกระดอง",
    "Lobster": "กุ้งมังกร",
    "Blue crab": "ปูม้า",
    "Honey bee": "ผึ้งน้ำผึ้ง",
    "Monarch butterfly": "ผีเสื้อจักรพรรดิ",
    "Common housefly": "แมลงวันบ้าน",
    "Seven-spotted ladybird": "เต่าทองเจ็ดจุด",
    "Praying mantis": "ตั๊กแตนตำข้าว",
    "Grasshopper": "ตั๊กแตน",
    "Emperor dragonfly": "แมลงปอบ้านจักรพรรดิ",
    "Elephant" : "ช้าง",
    "Giraffe" : "ยีราฟ",
    "Zebra" : "ม้าลาย",
    "Hippopotamus" : "ฮิปโปโปเตมัส",
    "Rhino" : "แรด",
    "Cheetah" : "เสือชีต้า",
    "Leopard" : "เสือดาว",
    "Lion" : "สิงโต",
    "Jaguar" : "เสือจากัวร์",
    "Mosquito" : "ยุง",
    #plant vs zombie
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
    "Soybean": "ถั่วเหลือง",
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

SPECIES_TH_CASEFOLD = {
    name.casefold(): translated_name
    for name, translated_name in SPECIES_TH.items()
}

SPECIES_TH_ENGLISH_CASEFOLD = {}
for english_name, thai_name in SPECIES_TH.items():
    SPECIES_TH_ENGLISH_CASEFOLD.setdefault(thai_name.casefold(), english_name)
    for thai_alias in re.split(r"\s*/\s*", thai_name):
        if thai_alias:
            SPECIES_TH_ENGLISH_CASEFOLD.setdefault(thai_alias.casefold(), english_name)


def translate_common_species_name(species_name, selected_language):
    if species_name is None:
        return ""

    normalized_name = str(species_name).strip()
    normalized_name = re.sub(r"\s*\([^)]*\)\s*$", "", normalized_name).strip()
    normalized_name = normalized_name.casefold()
    if normalized_name.startswith("domestic "):
        normalized_name = normalized_name[len("domestic "):]

    translated_name = SPECIES_TH_CASEFOLD.get(normalized_name)
    canonical_name = normalized_name
    if not translated_name:
        english_name = SPECIES_TH_ENGLISH_CASEFOLD.get(normalized_name)
        if english_name:
            canonical_name = english_name.casefold()
            translated_name = SPECIES_TH[english_name]

    if not translated_name:
        singular_candidates = []
        if normalized_name.endswith("ies"):
            singular_candidates.append(f"{normalized_name[:-3]}y")
        if normalized_name.endswith("es"):
            singular_candidates.append(normalized_name[:-2])
        if normalized_name.endswith("s"):
            singular_candidates.append(normalized_name[:-1])

        for candidate in singular_candidates:
            translated_name = SPECIES_TH_CASEFOLD.get(candidate)
            if translated_name:
                canonical_name = candidate
                break

    if not translated_name and " " not in normalized_name and "/" not in normalized_name:
        name_parts = re.split(r"[\s/]+", normalized_name)
        if name_parts:
            genus_candidate = name_parts[0]
            translated_name = SPECIES_TH_CASEFOLD.get(genus_candidate)
            if translated_name:
                canonical_name = genus_candidate

    if not translated_name:
        return species_name

    if selected_language == "ภาษาไทย":
        return translated_name

    return next(
        name for name in SPECIES_TH
        if name.casefold() == canonical_name
    )

THAI_SPECIES_SEARCH_NAMES = {}
for english_name, thai_names in SPECIES_TH.items():
    for thai_name in re.split(r"\s*/\s*", thai_names):
        if thai_name:
            THAI_SPECIES_SEARCH_NAMES.setdefault(thai_name.casefold(), english_name)


# ========== LANGUAGE SUPPORT ==========
LANGS = {
    "ภาษาไทย": {
        # ===== Header =====
        "title": "การถอดรหัสดีเอ็นเอของมนุษย์ด้วยชีวสารสนเทศ",
        "subtitle": "เปรียบเทียบลำดับนิวคลีโอไทด์ของยีน ND5 ในไมโทคอนเดรียระหว่างสิ่งมีชีวิต ตารางความคล้ายคลึงของลำดับและแผนภูมิวิวัฒนาการ",

        # ===== Controls =====
        "select_species": "กรุณาเลือกสิ่งมีชีวิตตัวอย่าง (อย่างน้อย 2 ชนิด)",
        "choose_options": "เลือกสิ่งมีชีวิต",
        "available": "สิ่งมีชีวิตทั้งหมด",
        "selected": "สิ่งมีชีวิตที่เลือก",
        "fetch": "ดึงข้อมูล",
        "select_all": "เลือกทั้งหมด",
        "add_species": "เพิ่มสิ่งมีชีวิตของคุณเอง",
        "search_species": "ค้นหาสิ่งมีชีวิตจาก NCBI",
        "search_placeholder": "ชื่อสามัญ ชื่อวิทยาศาสตร์ หรือชื่อภาษาไทย",
        "search_button": "ค้นหา",
        "searching": "กำลังค้นหาข้อมูล...",
        "validating_accession": "กำลังตรวจสอบข้อมูล...",
        "search_results": "ผลการค้นหา",
        "mitochondrial_genome": "จีโนมไมโทคอนเดรียที่มีการระบุยีน ND5",
        "no_search_results": "ไม่พบข้อมูล",
        "thai_search_no_results": "ไม่พบข้อมูล ND5 ที่ตรงกับคำค้นหาภาษาไทยนี้ กรุณาใช้ชื่อสามัญภาษาอังกฤษหรือชื่อวิทยาศาสตร์ ขออภัยในความไม่สะดวก",
        "search_failed": "ค้นหา NCBI ไม่สำเร็จ กรุณาลองอีกครั้ง",
        "search_required": "กรุณากรอกชื่อสามัญหรือชื่อวิทยาศาสตร์",
        "add_selected_species": "เพิ่มสิ่งมีชีวิตที่เลือก",
        "select_search_results": "เลือกสิ่งมีชีวิตที่ต้องการเพิ่ม",
        "no_species_selected": "กรุณาเลือกอย่างน้อยหนึ่งชนิด",
        "advanced_accession": "ขั้นสูง: กรอก NCBI Accession ของจีโนมไมโทคอนเดรีย",
        "advanced_accession_help": "ใช้ NCBI nucleotide/GenBank accession ของจีโนมไมโทคอนเดรียเท่านั้น ไม่ใช่ Gene ID หรือ Gene FASTA URL",
        "accession_number": "หมายเลข NCBI nucleotide accession",
        "accession_example": "เช่น NC_012920.1",
        "accession_required": "กรุณาระบุหมายเลข NCBI Accession",
        "species_added_named": "เพิ่มแล้ว: {name}",
        "add_species_button": "เพิ่มสิ่งมีชีวิต",
        "species_added": "เพิ่มสิ่งมีชีวิตแล้ว เลือกได้จากหมวดสิ่งมีชีวิตของคุณ",
        "invalid_accession": "ไม่พบข้อมูลยีน ND5 ใน accession นี้",
        "species_exists": "สิ่งมีชีวิตนี้มีอยู่ในรายการแล้ว",
        "need_two_valid": "ต้องมีลำดับ ND5 ที่ใช้งานได้อย่างน้อย 2 ลำดับ",
        "open_blast": "เปิด NCBI BLAST",

        # ===== Info =====
        "length": "ความยาวลำดับ ND5 (คู่เบส)",
        "preview": "ดูตัวอย่างลำดับเบส",
        "workflow_title": "ขั้นตอนการใช้งาน",
        "workflow_step1": "เลือกสิ่งมีชีวิตอย่างน้อย 2 ชนิดที่ต้องการนำมาเปรียบเทียบจากแถบด้านล่าง",
        "workflow_step2": "กดปุ่มดึงข้อมูล",
        "workflow_step3": "ดูตารางความคล้ายคลึงของลำดับ ND5 และแผนภูมิวิวัฒนาการด้านล่าง",
        "workflow_respond" : "หากท่านได้ใช้งานเว็บแอปพลิเคชันเรียบร้อยแล้วและมีข้อเสนอแนะหรือคำติชมใด ๆ กรุณาตอบแบบฟอร์ม: https://docs.google.com/forms/d/e/1FAIpQLSfO4ySu4_FiHhOjXz4w87gPZYcfBNikQpo8IeAqBrN9fH8QfA/viewform?usp=dialog",
        "nd5_note": "หมายเหตุ: ND5 เป็นยีนที่อยู่ในจีโนมไมโทคอนเดรีย โปรแกรมจะสกัดลำดับนิวคลีโอไทด์ของยีน ND5 จากข้อมูลไมโทคอนเดรียใน NCBI เพื่อนำมาเปรียบเทียบระหว่างสิ่งมีชีวิต",
        "fetch_help": "ค้นหาสิ่งมีชีวิตตามชื่อ แล้วเลือกอย่างน้อยสองชนิดเพื่อเปรียบเทียบ",
        "control_info": "เลือกสิ่งมีชีวิตที่ต้องการแล้วกดดึงข้อมูล เพื่อดึงข้อมูล ND5 จาก NCBI",

        # ===== Tabs =====
        "results": "ผลลัพธ์",
        "tree": "แผนภูมิวิวัฒนาการ",

        # ===== Outputs =====
        "identity": "ตารางความคล้ายคลึงของลำดับนิวคลีโอไทด์ของ ND5 (%)",
        "phylo_tree": "แผนภูมิวิวัฒนาการจากลำดับ ND5",

        # ===== States =====
        "spinner": "กำลังดึงข้อมูล ND5...",
        "no_results": "กรุณาดึงข้อมูล ND5 ก่อนเพื่อดูผลลัพธ์",
        "no_tree": "กรุณาดึงข้อมูล ND5 ก่อนเพื่อสร้างแผนภูมิวิวัฒนาการ",

        # ===== Messages =====
        "missing_nd5": "⚠️ สิ่งมีชีวิตต่อไปนี้ไม่พบข้อมูล ND5 ในฐานข้อมูล NCBI:",

        # ===== Expanders =====
        "tree_description": "แผนภูมินี้แสดงความสัมพันธ์ทางวิวัฒนาการที่ประมาณจากลำดับนิวคลีโอไทด์ของยีน ND5 ในไมโทคอนเดรีย สิ่งมีชีวิตที่อยู่ใกล้กันในโครงสร้างต้นไม้และมีบรรพบุรุษร่วมล่าสุดเดียวกันมีความสัมพันธ์ทางวิวัฒนาการใกล้ชิดกันมากกว่า ส่วนความยาวกิ่งแสดงความแตกต่างของลำดับ ND5 โดยทั่วไปกิ่งที่ยาวกว่าหมายถึงมีการเปลี่ยนแปลงของลำดับมากกว่า",

        "branch_length_note": "ความยาวกิ่งแสดงระดับการเปลี่ยนแปลงของลำดับ DNA ยีน ND5 โดยกิ่งยิ่งสั้นแสดงว่ามีการเปลี่ยนแปลงน้อย และกิ่งยิ่งยาวแสดงว่ามีการเปลี่ยนแปลงมาก ทั้งนี้ ความใกล้ชิดทางวิวัฒนาการต้องพิจารณาจากโครงสร้างการแตกแขนงและบรรพบุรุษร่วมด้วย ไม่ใช่ความยาวกิ่งเพียงอย่างเดียว \n\nหมายเหตุ: แผนภูมินี้แสดงความสัมพันธ์จากยีน ND5 ในไมโทคอนเดรียเพียงยีนเดียว จึงเป็นเพียงการประมาณความสัมพันธ์ทางวิวัฒนาการ ไม่สามารถใช้ยืนยันความใกล้ชิดทางวิวัฒนาการโดยรวมของสิ่งมีชีวิตได้",

        "tree_filter_note": "สิ่งมีชีวิตที่เพิ่มเองจะยังสามารถดูผลการเปรียบเทียบได้ แต่จะไม่ถูกนำไปใช้ในแผนภูมิวิวัฒนาการหลัก หากต้องการให้แสดงในแผนภูมิ กรุณาเลือกสิ่งมีชีวิตจากรายการที่มีอยู่แล้ว",

        "branch_color_note": "",
        "branch_number_note": "",

        "taxa_axis": "สิ่งมีชีวิต",
        "branch_axis": "ความยาวกิ่ง",

        "download_tree": "ดาวน์โหลดแผนภูมิวิวัฒนาการ (PNG)",
        "download_nd5": "ดาวน์โหลดลำดับ ND5 (FASTA)",
        "species": "สิ่งมีชีวิต"
    },

    "English": {
        # ===== Header =====
        "title": "ND5 Phylogenetic Explorer",
        "subtitle": "Compare mitochondrial ND5 nucleotide sequences across species – Phylogenetic Tree + Sequence Similarity Matrix",

        # ===== Controls =====
        "select_species": "Please select species (minimum 2)",
        "choose_options": "Choose species",
        "available": "Available species",
        "selected": "Selected",
        "fetch": "Fetch",
        "select_all": "Select all",
        "add_species": "Add your own species",
        "search_species": "Search NCBI for a species",
        "search_placeholder": "Common, scientific, or Thai name",
        "search_button": "Search",
        "searching": "Searching mitochondrial records for annotated ND5...",
        "validating_accession": "Validating ND5 record...",
        "search_results": "Search results",
        "mitochondrial_genome": "Mitochondrial genome with annotated ND5",
        "no_search_results": "No mitochondrial genomes with annotated ND5 were found.",
        "thai_search_no_results": "No ND5 records matched that Thai term. Try an English common name or scientific name.",
        "search_failed": "NCBI search failed. Please try again.",
        "search_required": "Enter a common or scientific name.",
        "add_selected_species": "Add selected species",
        "select_search_results": "Select species to add",
        "no_species_selected": "Select at least one species.",
        "advanced_accession": "Advanced: Enter mitochondrial NCBI accession",
        "advanced_accession_help": "Use a mitochondrial nucleotide/GenBank accession only; not a Gene ID or Gene FASTA URL.",
        "accession_number": "NCBI mitochondrial nucleotide accession",
        "accession_example": "e.g. NC_012920.1",
        "accession_required": "Please enter an NCBI accession number.",
        "species_added_named": "Added: {name}",
        "add_species_button": "Add species",
        "species_added": "Species added. Select them from the Your species group.",
        "invalid_accession": "No ND5 annotation was found for that accession.",
        "species_exists": "This species is already available.",
        "need_two_valid": "At least two valid ND5 sequences are required.",
        "open_blast": "Open NCBI BLAST",

        # ===== Info =====
        "length": "ND5 sequence length (base pairs)",
        "preview": "Preview ND5 sequences",
        "workflow_title": "Quick workflow",
        "workflow_step1": "Select at least two species.",
        "workflow_step2": "Click Fetch to retrieve ND5 data.",
        "workflow_step3": "View the ND5 Sequence Similarity Matrix and Phylogenetic Tree below.",
        "workflow_respond" : "If you have used this web application and have any feedback or suggestions, please fill out the form: https://docs.google.com/forms/d/e/1FAIpQLSfO4ySu4_FiHhOjXz4w87gPZYcfBNikQpo8IeAqBrN9fH8QfA/viewform?usp=dialog",
        "nd5_note": "Note: ND5 is a gene located in the mitochondrial genome. The program extracts the ND5 nucleotide sequence from mitochondrial records in NCBI and compares it across species.",
        "fetch_help": "Search species by name and select at least two for comparison.",
        "control_info": "Select species, then click Fetch to retrieve ND5 data from NCBI.",

        # ===== Tabs =====
        "results": "Results",
        "tree": "Phylogenetic Tree",

        # ===== Outputs =====
        "identity": "ND5 Nucleotide Sequence Similarity Matrix (%)",
        "phylo_tree": "Phylogenetic Tree from ND5 Sequences",

        # ===== States =====
        "spinner": "Fetching ND5 data...",
        "no_results": "Fetch ND5 data to see results.",
        "no_tree": "Fetch ND5 data to generate the phylogenetic tree.",

        # ===== Messages =====
        "missing_nd5": "The following species do not have ND5 data in NCBI:",

        # ===== Expanders =====
        "tree_description": "This phylogenetic tree shows evolutionary relationships estimated from mitochondrial ND5 nucleotide sequences. Species that share a more recent common node are interpreted as more closely related in this ND5-based tree. Branch length represents estimated sequence change: longer branches generally indicate greater ND5 sequence divergence.",

        "branch_length_note": "Branch length reflects the degree of ND5 sequence variation. Shorter branches indicate fewer sequence changes, while longer branches indicate more changes. Evolutionary relatedness should be interpreted using tree topology, shared common ancestry, and branch lengths together.\n\nCaution: This tree is an estimate based solely on the mitochondrial ND5 gene. It cannot establish overall evolutionary relationships or replace analyses based on multiple genes or whole genomes.",

        "tree_filter_note": "Custom-added taxa remain available for sequence comparison results but are excluded from the main phylogenetic tree. To include a taxon in the main tree, select a species from the supported main-species list. ",

        "branch_color_note": "",
        "branch_number_note": "",

        "taxa_axis": "Species",
        "branch_axis": "Branch length",

        "download_tree": "Download phylogenetic tree (PNG)",
        "download_nd5": "Download ND5 sequences (FASTA)",

        "species": "Species"
    }
}

# ========== SIDEBAR ==========
# ===============================

T = LANGS[language]

# map unique selector options to full names, keeping labels presentation-only
species_option_to_full = {}
species_full_to_option = {}
used_species_options = set()

for full_name in species_accessions:
    option_name = make_unique_short_name(full_name, used_species_options)
    used_species_options.add(option_name)
    species_option_to_full[option_name] = full_name
    species_full_to_option[full_name] = option_name

species_display = {}
used_display_names = set()
for full_name in species_accessions:
    short_name = get_short_species_name(full_name)
    display_name = translate_common_species_name(short_name, language)

    display_key = display_name.casefold()

    if display_key in used_display_names:
        display_name = full_name
        display_key = display_name.casefold()

    if display_key in used_display_names:
        display_name = f"{full_name} [{species_accessions[full_name]}]"
        display_key = display_name.casefold()

    used_display_names.add(display_key)
    species_display[full_name] = display_name


# DEBUG: show missing keys early

REQUIRED_KEYS = [
    "select_species", "fetch", "identity",
    "phylo_tree", "preview",
    "available", "selected"
]
for k in REQUIRED_KEYS:
    assert k in T, f"Missing LANG key: {k}"

# optional: small logo (uncomment and provide local path or URL)
# st.sidebar.image("logo.png", width=120)

st.markdown(f"""
<div style="padding: 1.5rem 0 1rem; border-bottom: 0.5px solid {THEME['BORDER']}; margin-bottom: 1.5rem;">
  <div style="display:flex; align-items:center; gap:10px; margin-bottom:6px;">
    <div style="width:32px;height:32px;border-radius:8px;background:#238636;
      display:flex;align-items:center;justify-content:center;
      color:#fff;font-size:13px;font-weight:600;letter-spacing:-0.5px;">N5</div>
    <span style="font-size:20px;font-weight:500;color:{THEME['TEXT']};letter-spacing:-0.3px;">{T['title']}</span>
  </div>
  <p style="font-size:13px;color:{THEME['TEXT_MUTED']};margin:0;padding-left:42px;">{T['subtitle']}</p>
</div>
""", unsafe_allow_html=True)

st.markdown(
    f"""
    <div style="padding: 0.75rem 1rem; border: 1px solid {THEME['BORDER']}; background: {THEME['PANEL_BG']}; border-radius: 16px; margin-bottom: 1.5rem;">
      <strong style="font-size:13px;color:{THEME['TEXT']};">{T['workflow_title']}</strong>
      <div style="font-size:13px;color:{THEME['TEXT_MUTED']}; margin-top:0.5rem; line-height:1.5;">
        • {T['workflow_step1']}<br>
        • {T['workflow_step2']}<br>
        • {T['workflow_step3']}<br>
        • {T['workflow_respond']}
      </div>
            <p style="font-size:12px;color:{THEME['TEXT_MUTED']}; margin:0.5rem 0 0; line-height:1.5;">{T['nd5_note']}</p>
    </div>
    """,
    unsafe_allow_html=True,
)

# ========== UI LAYOUT: control panel ==========
with st.container():

    # --- two-column row ---
    controls_col, info_col = st.columns([2.2, 1])

    # ===== LEFT: species selector + fetch button =====
    with controls_col:

        CATEGORIES = {
            "Hominins" if language == "English" else "กลุ่มมนุษย์": [
                "Human", "Neanderthal", "Denisovan",
            ],

            "Closest relatives to human" if language == "English" else "ลิงสายพันธุ์ที่ใกล้ชิดกับมนุษย์มากที่สุด": [
                "Chimpanzee", "Bonobo",
            ],

            "Great apes" if language == "English" else "ลิงไม่มีหางกลุ่มใหญ่": [
                "Eastern Gorilla", "Western Gorilla",
            ],

            "Orangutans" if language == "English" else "อุรังอุตัง": [
                "Bornean Orangutan", "Sumatran Orangutan",
            ],

            "Lesser apes" if language == "English" else "ลิงไม่มีหางกลุ่มเล็ก": [
                "Common Gibbon",
            ],

            "Old World monkeys" if language == "English" else "ลิงโลกเก่า": [
                "Rhesus Macaque",
                "Barbary Macaque",
                "Green Monkey",
                "Proboscis Monkey",
                "Black-and-White Colobus Monkeys",
            ],
        }

        if st.session_state["custom_species_accessions"]:
            CATEGORIES[
                "Your species" if language == "English" else "สายพันธุ์ของคุณ"
            ] = [
                species_full_to_option[name]
                for name in st.session_state["custom_species_accessions"]
                if name in species_full_to_option
            ]

        st.markdown(f"**{T['select_species']}**")

        selected_species = []

        with st.form(key="species_form"):

            for category, members in CATEGORIES.items():
                with st.expander(category, expanded=False):

                    for option_name in members:
                        full_name = species_option_to_full.get(option_name)
                        if not full_name:
                            continue

                        label = species_display.get(full_name, option_name)
                        key = f"chk_{full_name}"

                        if st.checkbox(label, key=key):
                            selected_species.append(full_name)

            fetch_col, select_all_col = st.columns(2)
            with fetch_col:
                fetch_clicked = st.form_submit_button(T["fetch"])
            with select_all_col:
                st.form_submit_button(
                    T["select_all"],
                    on_click=select_all_species,
                )

        if st.session_state.pop("custom_species_added_message", False):
            st.success(T["species_added"])

        if custom_species_error := st.session_state.pop("custom_species_error", None):
            st.warning(T[custom_species_error])

        with st.expander(T["add_species"], expanded=True):

            st.markdown(f"**🔎 {T['search_species']}**")

            search_species_clicked = st.session_state.get(
                "ncbi_species_search_loading", False
            )

            if not search_species_clicked:
                with st.form(key="ncbi_species_search_form"):
                    st.text_input(
                        T["search_placeholder"],
                        key="ncbi_species_query",
                    )

                    search_species_clicked = st.form_submit_button(
                        T["search_button"],
                        on_click=start_ncbi_species_search,
                    )

            if search_species_clicked:
                st.session_state.pop("ncbi_species_search_results", None)
                st.session_state.pop("ncbi_species_search_error", None)
                species_query = st.session_state.get("ncbi_species_query", "")

                if not species_query.strip():
                    st.session_state["ncbi_species_search_error"] = "search_required"

                else:
                    query = species_query.strip()
                    is_thai_query = bool(re.search(r"[\u0E00-\u0E7F]", query))
                    english_query = THAI_SPECIES_SEARCH_NAMES.get(
                        query.casefold(), query
                    )

                    st.session_state["ncbi_species_search_unmapped_thai"] = (
                        is_thai_query and english_query == query
                    )
                    try:
                        with st.spinner(T["searching"]):
                            st.session_state["ncbi_species_search_results"] = (
                                search_nd5_species(english_query)
                            )

                    except (
                        HTTPError,
                        URLError,
                        OSError,
                        ValueError,
                        RuntimeError,
                    ):
                        st.session_state["ncbi_species_search_error"] = "search_failed"

                st.session_state["ncbi_species_search_loading"] = False
                st.rerun()

            # ===== SEARCH ERROR =====
            if search_error := st.session_state.get(
                "ncbi_species_search_error"
            ):
                st.warning(T[search_error])

            # ===== SEARCH RESULTS =====
            search_results = st.session_state.get(
                "ncbi_species_search_results",
                []
            )

            if search_results:

                st.markdown(f"**{T['search_results']}**")

                search_query = st.session_state.get("ncbi_species_query", "").strip()
                thai_query_override = (
                    search_query if bool(re.search(r"[\u0E00-\u0E7F]", search_query)) else ""
                )

                selected_results = []

                with st.form(key="ncbi_species_results_form"):

                    for result in search_results:
                        result_common_name = (result.get("common_name") or "").strip()
                        result_label = translate_common_species_name(result_common_name, language)

                        if thai_query_override:
                            english_aliases = {
                                (result_common_name or "").casefold(),
                                (result.get("scientific_name") or "").casefold(),
                            }
                            if search_query.casefold() in english_aliases or (
                                THAI_SPECIES_SEARCH_NAMES.get(search_query.casefold())
                                and THAI_SPECIES_SEARCH_NAMES[search_query.casefold()].casefold()
                                == (result_common_name or "").casefold()
                            ):
                                result_label = search_query

                        if st.checkbox(
                            result_label,
                            key=f"ncbi_result_{result['accession']}",
                        ):
                            selected_results.append(result)

                        detail_bits = [
                            result["scientific_name"],
                            result.get("record_status", T["mitochondrial_genome"]),
                            f"{result.get('nd5_length', 0)} bp",
                            result["accession"],
                        ]
                        st.caption(" · ".join(detail_bits))

                    add_selected_clicked = st.form_submit_button(
                        T["add_selected_species"]
                    )

                # ===== ADD SELECTED SPECIES =====
                if add_selected_clicked:

                    if selected_results:

                        added_species = False

                        # Existing accessions
                        known_accessions = set(
                            species_accessions.values()
                        )

                        # Custom accessions already added
                        known_accessions.update(
                            st.session_state.get(
                                "custom_species_accessions",
                                {}
                            ).values()
                        )

                        # Existing scientific taxa
                        known_taxa = set()

                        for known_name in species_accessions:

                            # Example:
                            # Chimpanzee (Pan troglodytes)
                            #              ↓
                            # Pan troglodytes
                            taxon_match = re.search(
                                r"\(([^()]+)\)\s*$",
                                known_name,
                            )

                            if taxon_match:
                                known_taxa.add(
                                    _normalized_species_key(
                                        taxon_match.group(1)
                                    )
                                )

                        # Custom species taxa
                        for custom_name in st.session_state.get(
                            "custom_species_accessions",
                            {}
                        ):

                            taxon_match = re.search(
                                r"\(([^()]+)\)\s*$",
                                custom_name,
                            )

                            if taxon_match:
                                known_taxa.add(
                                    _normalized_species_key(
                                        taxon_match.group(1)
                                    )
                                )

                        # ===== PROCESS SELECTED RESULTS =====
                        for result in selected_results:

                            result_accession = (
                                result["accession"].strip()
                            )

                            result_scientific_name = (
                                result["scientific_name"].strip()
                            )

                            search_query = st.session_state.get("ncbi_species_query", "").strip()
                            thai_query_override = (
                                search_query if bool(re.search(r"[\u0E00-\u0E7F]", search_query)) else ""
                            )

                            taxon_key = _normalized_species_key(
                                result_scientific_name
                            )

                            # Skip duplicate accession or species
                            if (
                                result_accession in known_accessions
                                or taxon_key in known_taxa
                            ):
                                continue

                            result_common_name = (
                                result["common_name"].strip()
                            )

                            if not result_common_name:
                                result_common_name = (
                                    result_scientific_name
                                )

                            if thai_query_override:
                                result_common_name = thai_query_override

                            # Create:
                            # Common name (Scientific name)
                            if (
                                result_scientific_name
                                and result_scientific_name.casefold()
                                != result_common_name.casefold()
                            ):
                                custom_full_name = (
                                    f"{result_common_name} "
                                    f"({result_scientific_name})"
                                )
                            else:
                                custom_full_name = (
                                    result_common_name
                                )

                            # Prevent duplicate name
                            if custom_full_name in species_accessions:
                                continue

                            if custom_full_name in st.session_state.get(
                                "custom_species_accessions",
                                {}
                            ):
                                continue

                            # Add species
                            st.session_state[
                                "custom_species_accessions"
                            ][custom_full_name] = result_accession

                            known_accessions.add(
                                result_accession
                            )

                            known_taxa.add(
                                taxon_key
                            )

                            added_species = True

                        if added_species:

                            st.session_state[
                                "custom_species_added_message"
                            ] = True

                            st.session_state.pop(
                                "ncbi_species_search_results",
                                None,
                            )

                            st.rerun()

                        else:
                            st.warning(
                                T["species_exists"]
                            )

                    else:
                        st.warning(
                            T["no_species_selected"]
                        )

            elif "ncbi_species_search_results" in st.session_state:

                no_results_message = (
                    T["thai_search_no_results"]
                    if st.session_state.get("ncbi_species_search_unmapped_thai")
                    else T["no_search_results"]
                )
                st.info(no_results_message)

            # ==================================================
            # ADVANCED ACCESSION
            # ==================================================

            with st.expander(
                T["advanced_accession"],
                expanded=False,
            ):

                st.caption(
                    T["advanced_accession_help"]
                )

                with st.form(
                    key="advanced_accession_form",
                    clear_on_submit=True,
                    border=False,
                ):

                    advanced_accession = st.text_input(
                        T["accession_number"],
                        placeholder=T["accession_example"],
                    )

                    advanced_add_clicked = st.form_submit_button(
                        T["add_species_button"]
                    )

                if advanced_add_clicked:

                    accession = advanced_accession.strip()

                    if not accession:

                        st.warning(
                            T["accession_required"]
                        )

                    else:

                        accession = normalize_ncbi_identifier(accession)
                        if not is_valid_ncbi_nucleotide_accession(accession):
                            st.warning(T["invalid_accession"])
                        else:
                            known_accessions = set(
                                species_accessions.values()
                            )
                            known_accessions.update(
                                st.session_state.get(
                                    "custom_species_accessions",
                                    {}
                                ).values()
                            )

                            if accession in known_accessions:
                                st.warning(T["species_exists"])
                            else:
                                try:
                                    with Entrez.efetch(
                                        db="nucleotide",
                                        id=accession,
                                        rettype="gb",
                                        retmode="text",
                                    ) as accession_handle:
                                        accession_record = SeqIO.read(accession_handle, "genbank")

                                    nd5_feature = find_nd5_feature(accession_record)
                                    if nd5_feature is None:
                                        raise ValueError("No ND5 feature in accession")

                                    nd5_sequence = nd5_feature.extract(accession_record.seq)
                                    if nd5_sequence is None or len(nd5_sequence) < 200:
                                        raise ValueError("ND5 sequence is too short")

                                    scientific_name = accession_record.annotations.get("organism", "").strip() or accession
                                    species_name = build_species_label(scientific_name)

                                except (ValueError, OSError, HTTPError, URLError, RuntimeError):
                                    st.warning(T["invalid_accession"])
                                else:
                                    st.session_state[
                                        "custom_species_accessions"
                                    ][species_name] = accession
                                    st.session_state[
                                        "custom_species_added_message"
                                    ] = True
                                    st.rerun()

    # ===== RIGHT: info panel =====
    with info_col:
        st.markdown(
            f"""
            <div style="padding:1rem; border:1px solid {THEME['BORDER']}; border-radius:16px; background:{THEME['PANEL_BG']};">
              <p style="margin:0 0 0.75rem; font-size:13px; color:{THEME['TEXT_MUTED']};">{T['control_info']}</p>
              <div style="display:grid; gap:0.75rem;">
                <div style="padding:0.8rem; background:#111827; border-radius:12px;">
                  <strong style="font-size:12px; color:{THEME['TEXT']};">{T['available']}</strong>
                  <div style="font-size:20px; color:{THEME['TEXT']};">{len(species_accessions)}</div>
                </div>
                <div style="padding:0.8rem; background:#111827; border-radius:12px;">
                  <strong style="font-size:12px; color:{THEME['TEXT']};">{T['selected']}</strong>
                  <div style="font-size:20px; color:{THEME['TEXT']};">{len(selected_species)}</div>
                </div>
              </div>
            </div>
            """,
            unsafe_allow_html=True,
        )

        # ========== CACHING FOR FETCH ==========
@st.cache_data(show_spinner=False)
def extract_nd5_cached(accession):
    accession = accession.strip()
    if not accession:
        return None

    try:
        with Entrez.efetch(
            db="nucleotide",
            id=accession,
            rettype="gb",
            retmode="text"
        ) as nd5_record_handle:
            record = SeqIO.read(nd5_record_handle, "genbank")

        nd5_feature = find_nd5_feature(record)
        if nd5_feature is None:
            return None

        nd5_sequence = nd5_feature.extract(record.seq)
        if nd5_sequence is None or len(nd5_sequence) < 200:
            return None

        seq_text = str(nd5_sequence).upper()
        if not re.fullmatch(r"[ACGTN]+", re.sub(r"\s+", "", seq_text)):
            return None

        return nd5_sequence

    except (ValueError, OSError, HTTPError, URLError, RuntimeError) as error:
        print(f"ND5 extraction failed for {accession}: {error}")
        return None


def accession_is_valid_nd5(accession):
    normalized = normalize_ncbi_identifier(accession)
    if not normalized or not is_valid_ncbi_nucleotide_accession(normalized):
        return False
    return extract_nd5_cached(normalized) is not None


if advanced_species_pending := st.session_state.pop(
    "advanced_species_add_pending", None
):
    advanced_accession_to_add = advanced_species_pending["accession"].strip()
    advanced_species_label = advanced_species_pending["name"]
    known_accessions = {
        accession.strip().casefold()
        for accession in species_accessions.values()
    }
    known_accessions.update(
        accession.strip().casefold()
        for accession in st.session_state["custom_species_accessions"].values()
    )

    if not advanced_accession_to_add:
        st.session_state["custom_species_error"] = "invalid_accession"
    elif advanced_accession_to_add.casefold() in known_accessions:
        st.session_state["custom_species_error"] = "species_exists"
    elif not accession_is_valid_nd5(advanced_accession_to_add):
        st.session_state["custom_species_error"] = "invalid_accession"
    else:
        if not advanced_species_label:
            try:
                with Entrez.efetch(
                    db="nucleotide",
                    id=advanced_accession_to_add,
                    rettype="gb",
                    retmode="text",
                ) as taxonomy_handle:
                    advanced_record = SeqIO.read(taxonomy_handle, "genbank")
                advanced_species_label = advanced_record.annotations.get(
                    "organism", ""
                ).strip()
            except (ValueError, OSError, HTTPError, URLError, RuntimeError):
                advanced_species_label = ""

        if not advanced_species_label:
            advanced_species_label = f"Species {advanced_accession_to_add}"

        st.session_state["custom_species_accessions"][advanced_species_label] = (
            advanced_accession_to_add
        )
        st.session_state["custom_species_added_message"] = True
        st.rerun()


@st.cache_data(show_spinner=False)
def build_nd5_fasta_download(accessions, species_names):
    records = []
    for accession, name in zip(accessions, species_names):
        try:
            nd5_seq = extract_nd5_cached(accession)
            if nd5_seq is None:
                continue
            records.append(
                SeqRecord(
                    nd5_seq,
                    id=name,
                    description=f"ND5 from {accession}"
                )
            )
            time.sleep(0.4)
        except Exception as e:
            print(f"Error building FASTA for {accession}: {e}")

    output = BytesIO()
    SeqIO.write(records, output, "fasta")
    return output.getvalue()


# ========== HELPERS ==========
def percent_identity(seq1, seq2):
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(str(seq1), str(seq2))[0]

    matches, valid = 0, 0
    for base1, base2 in zip(str(alignment[0]), str(alignment[1])):
        if base1 == "-" or base2 == "-":
            continue
        valid += 1
        if base1 == base2:
            matches += 1
    return round(matches / valid * 100, 2) if valid > 0 else 0.0

def translate_species(species_name, selected_language):
    return translate_common_species_name(species_name, selected_language)


def cell_color(cell_value):
    if not isinstance(cell_value, float):
        return THEME["SIDEBAR_BG"], THEME["TEXT"]
    if cell_value == 100.0:
        return "#165423", "#ffffff"
    branch_color_norm = max(0.15, min(0.85, (cell_value - 20) / 80))
    red, green, blue, *_ = cmap(branch_color_norm)
    background_color = mcolors.to_hex((red, green, blue))
    brightness = 0.299 * red + 0.587 * green + 0.114 * blue
    text_color = "#0d1117" if brightness > 0.55 else "#e6edf3"
    return background_color, text_color


def calc_gc(sequence):
    sequence = str(sequence).upper().replace("-", "")
    if len(sequence) == 0:
        return 0.0
    return round((sequence.count("G") + sequence.count("C")) / len(sequence) * 100, 2)


# ========== PROCESS: FETCH ND5 ==========
if fetch_clicked:
    eligible_species = [
        eng_name for eng_name in selected_species if is_tree_eligible_species(eng_name)
    ]

    if len(selected_species) < 2:
        st.warning(T["select_species"])
    else:
        full_nd5_seqs = {}
        missing_species = []

        for eng_name in selected_species:
            acc = species_accessions[eng_name]
            seq = extract_nd5_cached(acc)

            if seq is None:
                missing_species.append(species_display.get(eng_name, eng_name))
                continue

            display_name = species_display.get(eng_name, eng_name)
            full_nd5_seqs[display_name] = seq

        if len(eligible_species) != len(selected_species):
            st.info(T["tree_filter_note"])

        if len(full_nd5_seqs) < 2:
            st.warning(T["need_two_valid"])
            st.session_state.pop("identity_df", None)
            st.session_state.pop("tree", None)
            st.session_state.pop("avg_identity", None)
            st.session_state.pop("nd5_seqs", None)
            st.session_state.pop("raw_nd5_seqs", None)
            st.session_state.pop("nd5_lengths", None)
            st.session_state.pop("valid_species", None)
        else:
            nd5_lengths = {k: len(v) for k, v in full_nd5_seqs.items()}
            st.session_state["nd5_lengths"] = nd5_lengths
            st.session_state["raw_nd5_seqs"] = full_nd5_seqs.copy()
            st.session_state["valid_species"] = list(full_nd5_seqs.keys())
            st.session_state["nd5_seqs"] = full_nd5_seqs

            species_names = list(full_nd5_seqs)
            identity_values = np.eye(len(species_names), dtype=float) * 100.0
            for row_index, name_a in enumerate(species_names):
                for column_index in range(row_index + 1, len(species_names)):
                    name_b = species_names[column_index]
                    identity = percent_identity(
                        full_nd5_seqs[name_a],
                        full_nd5_seqs[name_b],
                    )
                    identity_values[row_index, column_index] = identity
                    identity_values[column_index, row_index] = identity

            st.session_state["identity_df"] = pd.DataFrame(
                identity_values,
                index=species_names,
                columns=species_names,
            )

            if missing_species:
                st.warning(
                    f"{T['missing_nd5']}\n\n"
                    + ", ".join(missing_species)
                )

            mask = ~np.eye(len(full_nd5_seqs), dtype=bool)
            avg_identity = st.session_state["identity_df"].values[mask].mean()
            st.session_state["avg_identity"] = round(avg_identity, 1)

            if len(eligible_species) >= 2:
                tree_nd5_seqs = {
                    name: seq for name, seq in full_nd5_seqs.items()
                    if any(
                        selected_label == name
                        for selected_label in [species_display.get(item, item) for item in eligible_species]
                    )
                }

                if len(tree_nd5_seqs) >= 2:
                    tree_names = list(tree_nd5_seqs.keys())
                    tree_identity_values = st.session_state["identity_df"].loc[
                        tree_names,
                        tree_names,
                    ].to_numpy(dtype=float)
                    tree_distance_rows = [
                        [
                            1.0 - tree_identity_values[row_index, column_index] / 100.0
                            for column_index in range(row_index + 1)
                        ]
                        for row_index in range(len(tree_names))
                    ]

                    distance_matrix = DistanceMatrix(tree_names, tree_distance_rows)
                    tree = DistanceTreeConstructor().nj(distance_matrix)
                    tree.ladderize()

                    for clade in tree.find_clades():
                        if clade.name and clade.name.startswith("Inner"):
                            clade.name = None

                    st.session_state["tree"] = tree
                else:
                    st.session_state.pop("tree", None)
            else:
                st.session_state.pop("tree", None)

# ========== SHOW ND5 LENGTHS (compact) ==========
if "nd5_seqs" in st.session_state:
    seqs = st.session_state["nd5_seqs"]

    # ── divider label ──
    st.markdown(f"""
    <p style="font-size:11px;font-weight:500;color:{THEME['TEXT_MUTED']};
      text-transform:uppercase;letter-spacing:0.06em;margin:1.5rem 0 0.5rem;">
      {'Overview' if language == 'English' else 'ภาพรวม'}
    </p>
    """, unsafe_allow_html=True)

    # ── 2-column stats row ──
    s1, s2 = st.columns(2)

    # Average identity
    avg_identity = st.session_state.get("avg_identity")
    avg_value = f"{avg_identity}%" if avg_identity is not None else "—"

    s1.metric(
        "Avg similarity" if language == "English" else "ความคล้ายคลึงเฉลี่ย",
        avg_value
    )

    # ND5 length (range)
    lengths = st.session_state.get("nd5_lengths", {})

    if lengths:
        min_len = min(lengths.values())
        max_len = max(lengths.values())
        value = f"{min_len}-{max_len} bp" if min_len != max_len else f"{min_len} bp"
    else:
        value = "—"

    s2.metric(
        "ND5 length" if language == "English" else "ความยาว ND5",
        value
    )

    st.markdown("<div style='margin-bottom:1rem;'></div>", unsafe_allow_html=True)

    # ── per-species lengths ──
    st.markdown(f"""
    <p style="font-size:11px;font-weight:500;color:{THEME['TEXT_MUTED']};
      text-transform:uppercase;letter-spacing:0.06em;margin:0 0 0.5rem;">
      {T['length']}
    </p>
    """, unsafe_allow_html=True)

    length_cards = []
    for name in seqs:
        real_len = st.session_state["nd5_lengths"][name]
        display_name = html.escape(translate_species(name, language))
        length_cards.append(
            f'<div style="min-width:0;padding:0.65rem 0.75rem;border:1px solid {THEME["BORDER"]};'
            f'border-radius:0.65rem;background:{THEME["PANEL_BG"]};">'
            f'<div style="font-size:0.85rem;line-height:1.3;overflow-wrap:anywhere;'
            f'color:{THEME["TEXT_MUTED"]};">{display_name}</div>'
            f'<div style="margin-top:0.25rem;font-size:1.05rem;font-weight:600;'
            f'color:{THEME["TEXT"]};">{real_len:,} bp</div></div>'
        )

    st.markdown(
        "<div style='display:grid;grid-template-columns:repeat(auto-fit,minmax(135px,1fr));gap:0.5rem;'>"
        + "".join(length_cards)
        + "</div>",
        unsafe_allow_html=True,
    )

    with st.expander(T["preview"]):
        for name, seq in seqs.items():
            st.markdown(f"**{name}**")
            st.code(seq[:120] + ("..." if len(seq) > 120 else ""))

        # Translated download button at the bottom of the preview
        try:
            raw_seqs = st.session_state.get("raw_nd5_seqs", seqs)
            fasta_buf = BytesIO()
            for name, seq in raw_seqs.items():
                fasta_buf.write(f">{name}\n".encode("utf-8"))
                s = str(seq).replace("-", "")
                fasta_buf.write(s.encode("utf-8"))

            st.download_button(
                T["download_nd5"],
                data=fasta_buf.getvalue(),
                file_name="nd5_sequences.fasta",
                mime="text/x-fasta",
                key="download_nd5_preview",
            )
        except Exception:
            pass

# ========== TABS FOR RESULTS / TREE ==========
tab_results, tab_tree = st.tabs([
    T["results"],
    T["tree"]
])

# ===============================
# RESULTS TAB
# ===============================
with tab_results:
    st.subheader(T["results"])

    df = st.session_state.get("identity_df")

    if df is not None:

        # ===== translate row + column labels =====
        df_display = df.copy()

        df_display.index = [
            translate_species(i, language) for i in df_display.index
        ]
        df_display.columns = [
            translate_species(c, language) for c in df_display.columns
        ]

        bounds = [75, 82, 88, 93, 97, 100]
        colors = ["#d73027", "#fc8d59", "#fee08b", "#91cf60", "#1a9850"]
        
        cmap = mcolors.ListedColormap(colors)
        norm = mcolors.BoundaryNorm(bounds, cmap.N)

        fig, ax = plt.subplots(
            figsize=(max(12, len(df_display) * 0.9), max(8, len(df_display) * 0.6)),
            dpi=120,
            facecolor=THEME["PANEL_BG"],
        )
        fig.patch.set_facecolor(THEME["PANEL_BG"])
        ax.set_facecolor(THEME["PANEL_BG"])

        ax.imshow(df_display.values, cmap=cmap, norm=norm, aspect="auto")

        ax.set_xticks(np.arange(df_display.shape[1]))
        ax.set_yticks(np.arange(df_display.shape[0]))
        ax.set_xticklabels(df_display.columns, rotation=45, ha="right", fontsize=12)
        ax.set_yticklabels(df_display.index, fontsize=12)
        ax.set_title(T["identity"], pad=12, fontsize=18, color="#9CA3AF")

        for i in range(df_display.shape[0]):
            for j in range(df_display.shape[1]):
                val = df_display.iat[i, j]
                rgba = cmap(norm(val))
                brightness = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
                text_color = "black" if brightness > 0.55 else "white"
                ax.text(
                    j,
                    i,
                    f"{val:.2f}%",
                    ha="center",
                    va="center",
                    color=text_color,
                    fontsize=10,
                )

        fig.subplots_adjust(left=0.04, right=0.99, top=0.92, bottom=0.30)
        ax.tick_params(axis="x", labelsize=12, colors="#9CA3AF")
        ax.tick_params(axis="y", labelsize=12, colors="#9CA3AF")
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_xlabel("", color="#9CA3AF")
        ax.set_ylabel("", color="#9CA3AF")

        ax.set_xlim(-0.5, df_display.shape[1] - 0.5)
        ax.set_ylim(df_display.shape[0] - 0.5, -0.5)
        ax.grid(False)
        fig.tight_layout()

        st.pyplot(fig)
        plt.close(fig)

        # ===== PAIRWISE DETAIL VIEW =====
        if df is not None and "nd5_seqs" in st.session_state:
            st.markdown("---")

            # ===== INSTRUCTION =====
            st.caption(
                "Select two species below to compare their ND5 similarity score."
                if language == "English"
                else "เลือกสปีชีส์สองชนิดเพื่อเปรียบเทียบความคล้ายคลึงของ ND5"
            )

            all_names = list(st.session_state["nd5_seqs"].keys())

            col_a, col_b = st.columns(2)
            with col_a:
                species_a = st.selectbox(
                    "Species A" if language == "English" else "สายพันธุ์ที่ 1",
                    options=all_names,
                    key="pair_a"
                )
            with col_b:
                species_b = st.selectbox(
                    "Species B" if language == "English" else "สายพันธุ์ที่ 2",
                    options=all_names,
                    index=min(1, len(all_names) - 1),
                    key="pair_b"
                )

            with st.expander(
                "Detail" if language == "English" else "รายละเอียด",
                expanded=True
            ):
                if species_a == species_b:
                    st.info("Select two different species." if language == "English" else "กรุณาเลือกสปีชีส์ที่แตกต่างกัน")
                else:
                    # pull identity score from existing df
                    # df index/columns are in display names already
                    score = st.session_state["identity_df"].loc[species_a, species_b]

                    if language == "English":
                        if score == 100:
                            delta_label = "Identical"
                            delta_desc = "No differences in the analyzed sequence."
                        elif score >= 98:
                            delta_label = "Nearly identical"
                            delta_desc = "Minimal differences in the analyzed sequence."
                        elif score >= 95:
                            delta_label = "Highly similar"
                            delta_desc = "Very closely related based on sequence similarity."
                        elif score >= 85:
                            delta_label = "Moderately similar"
                            delta_desc = "Shows some sequence divergence."
                        elif score >= 70:
                            delta_label = "Low similarity"
                            delta_desc = "Noticeable divergence between species."
                        else:
                            delta_label = "Divergent"
                            delta_desc = "Shows substantial sequence divergence."

                    else:
                        if score == 100:
                            delta_label = "เหมือนกันทุกประการ"
                            delta_desc = "ไม่มีความแตกต่างในลำดับที่วิเคราะห์"
                        elif score >= 98:
                            delta_label = "แทบจะเหมือนกัน"
                            delta_desc = "มีความแตกต่างกันน้อยมาก"
                        elif score >= 95:
                            delta_label = "ใกล้เคียงมาก"
                            delta_desc = "มีความใกล้เคียงกันของลำดับสูง"
                        elif score >= 85:
                            delta_label = "ใกล้เคียงกันในระดับปานกลาง"
                            delta_desc = "พบความแตกต่างของลำดับบางส่วน"
                        elif score >= 70:
                            delta_label = "ใกล้เคียงในระดับต่ำ"
                            delta_desc = "การแยกกันของสายพันธุ์ที่ชัดเจน"
                        else:
                            delta_label = "แตกต่างกันอย่างมาก"
                            delta_desc = "พบความแตกต่างของลำดับในระดับสูง"
                    # Determine color based on similarity
                    # 100% = Dark Green, 95-99% = Green, 80-94% = Orange, <80% = Red
                    
                    if score >= 98:
                        color_hex = "#165423" 
                    elif score >= 95:
                        color_hex = "#238636" 
                    elif score >= 85:
                        color_hex = "#ffb700" 
                    elif score >= 70:
                        color_hex = "#fc8d59"  
                    else:
                        color_hex = "#dc2626"  

                    # Custom metric with exact colors
                    st.markdown(f"""
                    <div style="
                        background: {THEME['PANEL_BG']};
                        border: 1px solid {THEME['BORDER']};
                        border-radius: 12px;
                        padding: 16px 20px;
                        margin: 8px 0;
                    ">
                        <div style="
                            font-size: 13px;
                            color: {THEME['TEXT_MUTED']};
                            text-transform: uppercase;
                            letter-spacing: 0.05em;
                            margin-bottom: 4px;
                        ">
                            {species_a} ↔ {species_b}
                        </div>
                        <div style="
                            font-size: 32px;
                            font-weight: 600;
                            color: {THEME['TEXT']};
                            margin: 4px 0;
                        ">
                            {score:.2f}%
                        </div>
                        <div style="
                            display: inline-flex;
                            align-items: center;
                            gap: 6px;
                            background: {color_hex}20;
                            border: 1px solid {color_hex};
                            border-radius: 20px;
                            padding: 4px 12px;
                            font-size: 13px;
                            font-weight: 500;
                            color: {color_hex};
                        ">
                            {delta_label}
                        </div>
                    </div>
                    """, unsafe_allow_html=True)
                    
                    # Show interpretation below
                    st.caption(f"**{delta_label}**: {delta_desc}")
    else:
        st.info(T["no_results"])

# ===============================
# TREE TAB
# ===============================
with tab_tree:
    st.subheader(T["phylo_tree"])

    tree = deepcopy(st.session_state.get("tree"))

    if tree is None:
        st.info(T["no_tree"])
    else:
        for terminal in tree.get_terminals():
            terminal.name = translate_species(terminal.name, language)

        lengths = [
            clade.branch_length
            for clade in tree.find_clades()
            if clade.branch_length
        ]

        if lengths:
            max_len = max(lengths)
            for clade in tree.find_clades():
                if clade.branch_length:
                    clade.branch_length /= max_len

        n = len(tree.get_terminals())
        fig_height = max(5, min(20, n * 0.32))
        font_size = max(6, min(12, int(16 - n * 0.16)))

        fig = plt.figure(
            figsize=(10, fig_height),
            facecolor=THEME["PANEL_BG"]
        )
        fig.patch.set_facecolor(THEME["PANEL_BG"])
        ax = fig.add_subplot(111)
        ax.set_facecolor(THEME["PANEL_BG"])

        Phylo.draw(
            tree,
            axes=ax,
            do_show=False,
            show_confidence=False,
            label_func=lambda x: x.name if x.name else ""
        )

        TEXT_COLOR = "#9CA3AF"
        BRANCH_COLOR = "#CBD5E1"

        for text in ax.texts:
            text.set_fontproperties(font_prop)
            text.set_color(TEXT_COLOR)

        thai_font = None
        if os.path.exists(FONT_PATH):
            thai_font = font_manager.FontProperties(fname=FONT_PATH)

        for text in ax.texts:
            text.set_fontsize(font_size)
            text.set_color(TEXT_COLOR)
            if thai_font:
                text.set_fontproperties(thai_font)
                text.set_fontfamily("sans-serif")

        for collection in ax.collections:
            if isinstance(collection, LineCollection):
                collection.set_color(BRANCH_COLOR)
                collection.set_linewidth(2.4)
                collection.set_alpha(1.0)

        ax.margins(x=0.0, y=0.22)
        x0, x1 = ax.get_xlim()
        ax.set_xlim(left=max(0, x0 * 0.98), right=x1 * 1.02)
        ax.set_xlabel(
            T["branch_axis"],
            color=TEXT_COLOR,
            fontproperties=font_prop,
            labelpad=10,
            fontsize=9
        )
        ax.set_ylabel(
            T["taxa_axis"],
            color=TEXT_COLOR,
            fontproperties=font_prop,
            labelpad=10,
            fontsize=9
        )
        ax.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)

        terminals = tree.get_terminals()
        if terminals:
            curr_xlim = ax.get_xlim()
            ax.set_xlim(left=-0.04, right=curr_xlim[1] + 0.02)

        for spine in ax.spines.values():
            spine.set_visible(False)

        fig.tight_layout()
        fig.subplots_adjust(left=0.04, right=0.98, top=0.95, bottom=0.08)
        st.pyplot(fig, width="stretch")
        st.caption(T["branch_length_note"])

        buf = BytesIO()
        fig.savefig(
            buf,
            format="png",
            dpi=300,
            bbox_inches="tight",
            facecolor=fig.get_facecolor()
        )

        _, c, _ = st.columns([1, 2, 1])
        with c:
            st.download_button(
                T["download_tree"],
                data=buf.getvalue(),
                file_name="ND5_phylogenetic_tree.png",
                mime="image/png",
            )
        plt.close(fig)








# Update
# Language to make thai more natural well as much as I can. Kidda done
# Concidering if I should add to section to add your own ND5 (It's maybe a little hard lol) and maybe add a some more lesser apes. ok I'm not adding apes. done lol a little bug but not very concering
# Speaking of fetching things I SHOULD MAKE A SELECT ALL BUTTON (Why not earlier lol) done
# Thinking if I should "thanks for using , ขอบคุณที่ใช้งาน or something at the bottom of the page after fetching data. UH why though.
# Well yes I should have QR code for the site and make it drink coffee or something to make it always open. Done not sure about coffe though
# Need new photo in ภาคผนวก???? done
# this'll probably be the final update like V1.0 so I'm lazy as shi.
import math
import urllib3
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)
import streamlit as st
import requests
from src.Genetic_code import HYDROPHOBICITY, PKA_VALUES,DNA_THERMODYNAMICS
def calculate_tm(clean_sequence: str, dna_conc: float = 50e-9)->float:
    delta_h = 0.0
    delta_s = 0.0
    extremities = clean_sequence[0], clean_sequence[-1]
    for base in extremities:
        if base in ('G', 'C'):
            delta_h += 0.1
            delta_s += -2.8
        elif base in ('A', 'T'):
            delta_h += 2.3
            delta_s += 4.1
    for i in range(len(clean_sequence)-1):
        pair = clean_sequence[i:i+2]
        if pair in DNA_THERMODYNAMICS:
            h, s = DNA_THERMODYNAMICS[pair]
            delta_h += h
            delta_s += s
    R = 1.987
    tm = (delta_h * 1000) / (delta_s + R * math.log(dna_conc / 4)) - 273.15
    return round(tm, 2)
def protein_extraction(protein_chain:str, min_length:int=50):
    proteins = []
    segments = protein_chain.split('_')
    for segment in segments:
        start_index = segment.find('M')
        if start_index != -1:
            protein_segment = segment[start_index: ]
            if len(protein_segment) >= min_length:
                proteins.append(protein_segment)
    return proteins
def _crc64_uniprot(seq: str) -> str:
    poly = 0xD800000000000000
    table = []
    for i in range(256):
        crc = i
        for _ in range(8):
            if crc & 1:
                crc = (crc >> 1) ^ poly
            else:
                crc >>= 1
        table.append(crc)
    crc = 0
    for char in seq:
        crc = table[(crc ^ ord(char)) & 0xFF] ^ (crc >> 8)
    return format(int(crc), "016X")
@st.cache_data(show_spinner=False)
def identify_protein(protein: str) -> str:
    clean_seq = "".join(c for c in protein.upper() if c.isalpha())
    if not clean_seq:
        return "This protein is not recognized."
    crc_hash = _crc64_uniprot(clean_seq)
    url = "https://" + "rest.uniprot.org" + "/uniprotkb/search"
    params = {
        "query": f"checksum:{crc_hash}",
        "format": "json",
        "size": 1
    }
    try:
        res = requests.get(url, params=params, headers={"User-Agent": "Mozilla/5.0"}, timeout=10, verify=False)
        if res.status_code == 200:
            hits = res.json().get("results", [])
            if hits:
                acc = hits[0].get("primaryAccession", "")
                desc = hits[0].get("proteinDescription", {})
                rec_name = desc.get("recommendedName", {}).get("fullName", {}).get("value")
                if not rec_name:
                    sub_names = desc.get("submissionNames", [])
                    rec_name = sub_names[0].get("fullName", {}).get("value") if sub_names else "Recognized Protein"
                return f"{rec_name} ({acc})"
            return "Novel / Synthetic Sequence (Not in UniProt)"
        return f"UniProt API error {res.status_code}"
    except Exception as e:
        return f"UniProt error: {type(e).__name__} - {e}"
def protein_hydrophobicity(protein, window:int = 9)->list[float]:
    protein_profile = []
    scores = [HYDROPHOBICITY[aa] for aa in protein]
    for i in range(len(scores) - window + 1):
        slice_score = scores[i:i+window]
        avg_result = sum(slice_score) / window
        protein_profile.append(round(avg_result, 2))
    return protein_profile
def calculate_pi(protein:str)->float:
    for step in range(1401):
        ph = step / 100
        elect_charge = 0.0
        elect_charge +=  1 / (1 + 10 ** (ph - PKA_VALUES['N_term'] ))
        elect_charge +=  -1 / (1 + 10 ** (PKA_VALUES['C_term'] - ph ))
        for aa in protein:
             if aa in ['H', 'K', 'R' ]:
                 elect_charge += 1 / (1 + 10 ** (ph - PKA_VALUES[aa] ))
             elif aa in ['D', 'E', 'C', 'Y']:
                 elect_charge += -1 / (1 + 10 ** (PKA_VALUES[aa] - ph ))
             if elect_charge <= 0:
                 return round(ph, 2)
        ph += 0.01
    return 14.0
def charge_profile(protein: str):
        ph_values = []
        charges = []
        for step in range(57):
            ph = step * 0.25
            elect_charge = 0.0
            elect_charge += 1 / (1 + 10 ** (ph - PKA_VALUES['N_term']))
            elect_charge += -1 / (1 + 10 ** (PKA_VALUES['C_term'] - ph))
            for aa in protein:
                if aa in ['H', 'K', 'R']:
                    elect_charge += 1 / (1 + 10 ** (ph - PKA_VALUES[aa]))
                elif aa in ['D', 'E', 'C', 'Y']:
                    elect_charge += -1 / (1 + 10 ** (PKA_VALUES[aa] - ph))
                ph_values.append(ph)
                charges.append(round(elect_charge, 3))
        return ph_values, charges
@st.cache_data(show_spinner=False)
def _fetch_alphafold_pdb(uid: str) -> str | None:
    headers = {"User-Agent": "Mozilla/5.0"}
    api_url = "https://" + "alphafold.ebi.ac.uk" + f"/api/prediction/{uid}"
    try:
        meta = requests.get(api_url, headers=headers, timeout=15, verify=False)
        if meta.status_code == 200:
            entries = meta.json()
            if entries and isinstance(entries, list):
                pdb_url = entries[0].get("pdbUrl")
                if pdb_url:
                    pdb_res = requests.get(pdb_url, headers=headers, timeout=20, verify=False)
                    if pdb_res.status_code == 200 and "ATOM" in pdb_res.text:
                        return pdb_res.text
    except requests.RequestException:
        pass
    for ver in ("v4", "v6", "v3"):
        af_url = "https://" + "alphafold.ebi.ac.uk" + f"/files/AF-{uid}-F1-model_{ver}.pdb"
        try:
            res = requests.get(af_url, headers=headers, timeout=15, verify=False)
            if res.status_code == 200 and "ATOM" in res.text:
                return res.text
        except requests.RequestException:
            continue
    return None

@st.cache_data(show_spinner=False)
def predict_3d_structure(
        protein: str,
        uniprot_id: str | None = None,
        fallback_uniprot_id: str | None = None
) -> tuple[str | None, str]:
    clean_seq = protein.rstrip('*').strip().upper()
    if not clean_seq:
        return None, "Empty sequence"
    if uniprot_id and uniprot_id.isalnum():
        pdb_text = _fetch_alphafold_pdb(uniprot_id)
        if pdb_text:
            return pdb_text, f"AlphaFold DB ({uniprot_id})"
    if len(clean_seq) <= 400:
        esm_url = "https://" + "https://esmatlas.com" + "/foldSequence/v1/pdb/"
        try:
            res = requests.post(
                esm_url,
                data=clean_seq,
                headers={"User-Agent": "Mozilla/5.0"},
                timeout=25,
                verify=False
            )
            if res.status_code == 200 and "ATOM" in res.text:
                return res.text, "ESMFold AI Prediction (Mutant / De Novo)"
        except requests.RequestException:
            pass
    if fallback_uniprot_id and fallback_uniprot_id.isalnum():
        pdb_text = _fetch_alphafold_pdb(fallback_uniprot_id)
        if pdb_text:
            return pdb_text, f"AlphaFold Template ({fallback_uniprot_id}) + Mutation Mapping"
    raise RuntimeError("3D model unavailable (network timeout or unrecognized structure)")
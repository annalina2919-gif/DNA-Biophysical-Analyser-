from src.bio_utils import (
    clean_dna_sequence,
    dna_transcription_to_rna,
    mrna_translation_to_protein,
    sequence_compatibility,
)
from src.bio_physics import (
    calculate_pi,
    calculate_tm,
    protein_hydrophobicity,
)
from src.Genetic_code import (HYDROPHOBICITY)
def mutation_detector(wt_dna:str, dna_sample:str) :
    prot_positions = []
    dna_positions = []
    clean_wt_dna = clean_dna_sequence(wt_dna)
    clean_dna_sample = clean_dna_sequence(dna_sample)
    healthy_prot = mrna_translation_to_protein(dna_transcription_to_rna(clean_wt_dna))
    prot_sample = mrna_translation_to_protein(dna_transcription_to_rna(clean_dna_sample))
    healthy_str = healthy_prot[0] if healthy_prot else ""
    sample_str = prot_sample[0] if prot_sample else ""
    dna_dist = sequence_compatibility(clean_wt_dna, clean_dna_sample)
    prot_dist = sequence_compatibility(healthy_str, sample_str)
    if dna_dist == 100.0:
        mutation_type = "No mutation"
    elif prot_dist == 100.0:
        mutation_type = "Silent mutation"
    elif abs(len(clean_wt_dna) - len(clean_dna_sample)) %3 != 0:
        mutation_type = "Frame shift mutation"
    elif len(sample_str) < len(healthy_prot):
        mutation_type = "Nonsense mutation"
    else:
        mutation_type = "Missense mutation"
    for i in range (min(len(healthy_str), len(sample_str))):
        if healthy_str[i] != sample_str[i]:
            prot_positions.append(f"position {i+1}: {healthy_str[i]}->{sample_str[i]}")
    for i in range (min(len(clean_wt_dna), len(clean_dna_sample))):
        if clean_dna_sample[i] != clean_wt_dna[i]:
            dna_positions.append(f"position {i+1}: {clean_wt_dna[i]}->{clean_dna_sample[i]}")
    return {"Type": mutation_type,
            "Mutation position in the protein": prot_positions,
            "Mutation position in the DNA": dna_positions,
            "Healthy_prot": healthy_str,
            "Sample_prot": sample_str
            }
def biophysical_deltas(clean_wt_dna:str, clean_dna_sample:str, healthy_str:str, sample_str:str) -> dict:
    tm_wt = calculate_tm(clean_wt_dna)
    tm_sample = calculate_tm(clean_dna_sample)
    delta_tm = round(tm_sample - tm_wt, 2)
    if healthy_str and sample_str :
        pi_wt = calculate_pi(healthy_str)
        pi_sample = calculate_pi(sample_str)
        delta_pi = round(pi_sample - pi_wt, 2)
        hydro_wt = protein_hydrophobicity(healthy_str)
        hydro_sample = protein_hydrophobicity(sample_str)
    else:
        pi_wt = 0.0
        pi_sample = 0.0
        delta_pi = 0.0
        hydro_wt = []
        hydro_sample = []
    return {"tm_wt": tm_wt,
            "tm_sample": tm_sample,
            "delta_tm": delta_tm,
            "pi_wt": pi_wt,
            "pi_sample": pi_sample,
            "delta_pi": delta_pi,
            "hydro_wt": hydro_wt,
            "hydro_sample": hydro_sample
            }
def misfolding_risk_assessing(healthy_str:str, sample_str:str, delta_pi: float) -> str:
    if not sample_str:
        return "Critical risk (no functional protein produced)"
    risk = 0
    for i in range (min(len(healthy_str), len(sample_str))):
        if healthy_str[i] != sample_str[i]:
            hydro_wt = HYDROPHOBICITY [healthy_str[i]]
            hydro_sample = HYDROPHOBICITY [sample_str[i]]
            if hydro_wt * hydro_sample < 0 :
                risk += 2
    if abs(delta_pi) >=0.5:
        risk += 1
        if len(sample_str) < len(healthy_str) * 0.8:
            risk += 3
    if risk == 0:
        return "Low risk (no major structural impact)"
    elif risk <= 2:
        return "Moderate risk (local structural impact)"
    else:
        return "High risk (severe structural impact)"
def get_mutated_positions(healthy_str:str, sample_str:str) -> list|None:
    mutated_positions = []
    for i in range (min(len(healthy_str), len(sample_str))):
        if healthy_str[i] != sample_str[i]:
            mutated_positions.append(i + 1)
    return mutated_positions
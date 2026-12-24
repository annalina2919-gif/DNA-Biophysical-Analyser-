from src.input_handler import load_data
from src.Genetic_code import GENETIC_CODE
from src.Genetic_code import VALID_DNA_NUCLEOTIDES
def clean_dna_sequence(raw_sequence: str) -> str:
    #convert all characters to upper case
    clean_sequence = raw_sequence.upper()
    #remove all line breaks and spaces
    clean_sequence = clean_sequence.replace(" ", "")
    clean_sequence = clean_sequence.replace("\n", "")
    for base in clean_sequence:
        if base not in VALID_DNA_NUCLEOTIDES:
            raise ValueError(f"Invalid DNA nucleotide: {base}")
    #return fully cleaned sequence
    return clean_sequence
def dna_transcription_to_rna(clean_sequence: str) -> str:
    return clean_sequence.replace("T","U")
def mrna_translation_to_protein(mrna_sequence: str) ->list:
    protein_chain=[]
    current_protein_chain=""
    i=0
    translation=False
    while i<len(mrna_sequence)-2:
        codon=mrna_sequence[i:i+3]
        if translation==False:
            if codon=="AUG":
                translation=True
                current_protein_chain+="M"
                i=i+3
            else:
                i=i+1
        else:
            if codon in ["UAA","UAG","UGA"]:
                protein_chain.append(current_protein_chain)
                current_protein_chain=""
                translation=False
                i=i+3
            else:
                acid_amine = GENETIC_CODE[codon]
                current_protein_chain+=acid_amine
                i=i+3
    return protein_chain
def sequence_compatibility(sequence_A:str, sequence_B:str) -> float:
    line=len(sequence_A)+1
    column=len(sequence_B)+1
    grid=[[0]*column for _ in range(line)]
    for l in range(line):
        grid[l][0]=1
    for c in range(column):
        grid[0][c]=c
    for l in range(1,line):
        for c in range(1,column):
            if sequence_A[l-1] ==sequence_B[c-1]:
                cost=0
            else:
                cost=1
            insertion=grid[l][c-1]+1
            deletion=grid[l-1][c]+1
            substitution=grid[l-1][c-1]+cost
            grid[l][c]=min(insertion,deletion,substitution)
    distance_brute=grid[-1][-1]
    maximum_length=max(len(sequence_A),len(sequence_B))
    if maximum_length==0 :
        raise ValueError(f"Sequence is empty.")
    percentage=(1-(distance_brute/maximum_length))*100
    return percentage
def analyze_sequences(user_input) -> dict:
    sequences=load_data(user_input)
    results={}
    for name, raw_sequence in sequences.items():
        clean_sequence= clean_dna_sequence(raw_sequence)
        mrna_sequence=dna_transcription_to_rna(clean_sequence)
        protein_chain=mrna_translation_to_protein(mrna_sequence)
        results[name]={
            'Clean DNA':clean_sequence,
            'mRNA':mrna_sequence,
            'Protein chain':protein_chain
        }
    if len(sequences)>=2:
        gene_names= list(results.keys())
        seq_1= results[gene_names[0]]["Clean DNA"]
        seq_2=results[gene_names[1]]["Clean DNA"]
        score=sequence_compatibility(seq_1,seq_2)
        results["Compatibility"]=score
    return results
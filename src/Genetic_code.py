GENETIC_CODE={
    #phenylalanine
    "UUU":"F",
    "UUC":"F",
    #leucine
    "UUA":"L",
    "UUG":"L",
    "CUU":"L",
    "CUC":"L",
    "CUA":"L",
    "CUG":"L",
    #isoleucine
    "AUU":"I",
    "AUC":"I",
    "AUA":"I",
    #start_codon
    "AUG":"M",
    #valine
    "GUU":"V",
    "GUC":"V",
    "GUA":"V",
    "GUG":"V",
    #serine
    "UCU":"S",
    "UCC":"S",
    "UCA":"S",
    "UCG":"S",
    "AGU":"S",
    "AGC":"S",
    #prolyne
    "CCU":"P",
    "CCC":"P",
    "CCA":"P",
    "CCG":"P",
    #threonine
    "ACU":"T",
    "ACC":"T",
    "ACA":"T",
    "ACG":"T",
    #alanine
    "GCU":"A",
    "GCC":"A",
    "GCA":"A",
    "GCG":"A",
    #tyrosine
    "UAU":"Y",
    "UAC":"Y",
    #stop_codon
    "UAA":"_",
    "UAG":"_",
    "UGA":"_",
    #histidine
    "CAU":"H",
    "CAC":"H",
    #glutamine
    "CAA":"Q",
    "CAG":"Q",
    #asparagine
    "AAU":"N",
    "AAC":"N",
    #lysine
    "AAA":"K",
    "AAG":"K",
    #aspartic_acid
    "GAU":"D",
    "GAC":"D",
    #glutamic_acid
    "GAA":"E",
    "GAG":"E",
    #cysteine
    "UGU":"C",
    "UGC":"C",
    #tryptophan
    "UGG":"W",
    #arginine
    "CGU":"R",
    "CGC":"R",
    "CGA":"R",
    "CGG":"R",
    "AGA":"R",
    "AGG":"R",
    #glycine
    "GGU":"G",
    "GGC":"G",
    "GGA":"G",
    "GGG":"G",
    }
VALID_DNA_NUCLEOTIDES={"A","C","G","T"}
HYDROPHOBICITY = {
    'I':4.5, 'V':4.2, 'L':3.8, 'E':-3.5,
    'M':1.9, 'A':1.8, 'T':-0.7, 'G':-0.4,
    'W':-0.9, 'Y':-1.3, 'H':-3.2, 'P':-1.6,
    'Q':-3.5, 'D':-3.2, 'C':2.5, 'N':-3.5,
    'K':-3.9, 'R':-4.5, 'S':-0.8, 'F':2.8
}
DNA_THERMODYNAMICS = {
    'AA': (-7.9, -22.2), 'TT': (-7.9, -22.2),
    'AG': (-7.8, -21.0), 'TA': (-7.2, -21.3),
    'CA': (-8.5, -22.7), 'TG': (-8.5, -22.7),
    'GT': (-8.5, -22.4), 'AC': (-8.5, -22.4),
    'CT': (-7.8, -21.0), 'AT': (-7.2, -20.4),
    'GA': (-8.2, -22.2), 'TC': (-8.2, -22.2),
    'CG': (-10.6, -27.2), 'GC': (-10.6, -27.2),
    'GG': (-8.0, -19.9), 'CC': (-8.0, -19.9),
}
PKA_VALUES = {
    'N_term': 9.69,
    'C_term': 2.34,
    'D': 3.86,
    'E': 4.25,
    'C': 8.33,
    'Y': 10.07,
    'H': 6.00,
    'K': 10.53,
    'R': 12.48,
}
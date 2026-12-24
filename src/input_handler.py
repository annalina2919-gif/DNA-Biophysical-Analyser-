import csv
import os
def parse_raw_text(text ):
    """Handles one or more pasted DNA sequences"""
    sequences={}
    text = text.strip()
    if ">" in text:
        blocks= text.split(">")
        for block in blocks:
            lines = [line.strip() for line in block.splitlines() if line.strip()]
            if len(lines)>=2:
                header=lines[0]
                sequences[header]="".join(lines[1:])
    else:
        lines = [line.strip() for line in text.splitlines() if line.strip()]
        for index, line in enumerate(lines, start=1):
            sequences[f"Manual_Sequence_{index}"]=line
    return sequences
def parse_fasta(file_path):
    """converts a .fasta file or a .fa file to a dictionary format {header: sequence}"""
    sequences={}
    current_header= None
    sequence_chunks=[]
    with open(file_path,'r',encoding='utf-8') as file:
        for line in file:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if current_header:
                    sequences[current_header]="".join(sequence_chunks)
                current_header= line[1:].strip()
                sequence_chunks=[]
            else:
                sequence_chunks.append(line)
        if current_header:
            sequences[current_header]="".join(sequence_chunks)
    return sequences
def parse_fastq(file_path):
    """reads a .fastq file (1 sequence blok every 4 lines)."""
    sequences={}
    with open(file_path,'r',encoding='utf-8') as file:
        lines=[line.strip() for line in file if line.strip()]
        for i in range(0, len(lines), 4):
            if lines[i].startswith('@'):
                header=lines[i][1:].strip()
                sequence=lines[i+1]
                sequences[header]=sequence
    return sequences
def parse_csv(file_path):
    """it reads a .csv file (expects two columns: Name, Sequence)."""
    sequences={}
    with open(file_path,'r',encoding='utf-8') as file:
        reader = csv.reader(file)
        next(reader, None)
        for row in reader:
            if len(row)>=2:
                sequences[row[0].strip()]= row[1].strip()
    return sequences
def load_data(user_input):
    """Automatically detects the nature of the input,then routes it to the appropriate function."""
    if os.path.isfile(user_input):
        extension = os.path.splitext(user_input)[1].lower()
        if extension in ['.fasta', '.fa', '.fna']:
            return parse_fasta(user_input)
        elif extension == '.csv':
            return parse_csv(user_input)
        elif extension in ['.fastq', '.fq']:
            return parse_fastq(user_input)
        else:
            raise ValueError(f"Unsupported file type: {extension}")
    else:
        return parse_raw_text(user_input)
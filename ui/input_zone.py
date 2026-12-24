import os
import tempfile
import streamlit as st
from src.input_handler import load_data
def process_input(text_input:str, uploaded_file)-> dict[str, str]|None:
    if uploaded_file is not None:
        suffix = str(os.path.splitext(uploaded_file.name)[1])
        with tempfile.NamedTemporaryFile(delete=False, suffix=suffix) as tmp:
            tmp.write(uploaded_file.getvalue())
            tmp_path = tmp.name
        try:
            return load_data(tmp_path)
        finally:
            os.remove(tmp_path)
    elif text_input.strip():
        return load_data(text_input)
    return None
def sequence_box(title: str, default_seq:str, key_prefix: str)-> dict[str, str]|None :
    st.subheader(title)
    text_input = st.text_area(
        label="Enter sequence",
        value=default_seq,
        height=130,
        key=f"{key_prefix}text",
        )
    upload_file = st.file_uploader(
        label="FASTA, FASTQ, CSV, or TXT",
        type=["fasta", "fa", "fna", "fastq", "txt", "csv", "fq"],
        key=f"{key_prefix}file",
        )
    return process_input(text_input or '', upload_file)
def render_inputs(mode:str)->tuple[dict[str, str]|None, dict[str, str]|None]:
    render_example_library()
    if mode == "Single sequence":
        seq_data = sequence_box(title="Sequence", default_seq='', key_prefix="single")
        return seq_data, None
    wt_col, sample_col = st.columns(2)
    with wt_col:
        wt_data = sequence_box(title="Wild_Type (WT)", default_seq='', key_prefix="wt")
    with sample_col:
        sample_data = sequence_box(title="Patient Sample", default_seq='', key_prefix="sample")
    return wt_data, sample_data
def render_example_library():
    with st.expander("Example Library (Click to copy and paste below)"):
        st.caption("Click the copy icon on the top-right of any sequence box, then paste it into the input field.")
        examples = {
            "1. HBB Wild-Type (Normal Beta-Globin - 147 aa)": ">HBB_WT\nATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAA",
            "2. HBB Sickle-Cell Mutant (HbS / Glu6Val - 147 aa)": ">HBB_Sickle_HbS\nATGGTGCATCTGACTCCTGTGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAA",
            "3. HBB Hemoglobin C Mutant (HbC / Glu6Lys - 147 aa)": ">HBB_HbC_Mutant\nATGGTGCATCTGACTCCTAAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAA",
            "4. Human Insulin Wild-Type (Preproinsulin - 110 aa)": ">INS_WT\nATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGACCCAGCCGCAGCCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTACCTAGTGTGCGGGGAACGAGGCTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGACCTGCAGGTGGGGCAGGTGGAGCTGGGCGGGGGCCCTGGTGCAGGCAGCCTGCAGCCCTTGGCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAACAATGCTGTACCAGCATCTGCTCCCTCTACCAGCTGGAGAACTACTGCAACTAG",
            "5. Human Insulin Mutant (Cys96Tyr / Neonatal Diabetes - 110 aa)": ">INS_C96Y_Mutant\nATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGACCCAGCCGCAGCCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTACCTAGTGTGCGGGGAACGAGGCTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGACCTGCAGGTGGGGCAGGTGGAGCTGGGCGGGGGCCCTGGTGCAGGCAGCCTGCAGCCCTTGGCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAACAATGCTATACCAGCATCTGCTCCCTCTACCAGCTGGAGAACTACTGCAACTAG",
            "6. Human Ubiquitin Wild-Type (Single Analysis - 76 aa)": ">Ubiquitin_WT\nATGCAGATCTTCGTGAAAACCCTTACCGGCAAGACCATCACCCTTGAGGTGGAGCCCAGTGACACCATCGAAAATGTGAAGGCCAAGATCCAGGATAAGGAAGGCATTCCCCCCGACCAGCAGAGGCTCATCTTTGCAGGCAAGCAGCTGGAAGATGGCCGTACTCTTTCTGACTACAACATCCAGAAGGAGTCGACCCTGCACCTGGTCCTGCGTCTGAGAGGTGGTTAA",
        }
        selected_name = st.selectbox("Choose a biological reference:", list(examples.keys()))
        st.code(examples[selected_name], language="text")
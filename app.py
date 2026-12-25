import streamlit as st
import base64
from ui.sidebar import render_sidebar
from ui.input_zone import render_inputs
from ui.single_view import render_single_view
from ui.compare_view import render_compare_view
st.set_page_config(page_title="DNA and Biophysical Analyser", layout="wide")
def set_bg_image(image_path):
    with open(image_path, "rb") as f:
        encoded = base64.b64encode(f.read()).decode()
    st.markdown(
        f"""
        <style>
        .stApp, [data-testid="stAppViewContainer"] {{
            background-image: url("data:image/avif;base64,{encoded}") !important;
            background-size: cover !important;
            background-position: center !important;
            background-attachment: fixed !important;
        }}

        [data-testid="stHeader"] {{
            background: transparent !important;
        }}

        .block-container {{
            max-width: 1125px !important;
            background: rgba(255, 255, 255, 0.72) !important;
            backdrop-filter: blur(8px) !important;
            border-radius: 20px !important;
            padding: 2rem 2.5rem !important;
            margin-top: 2rem !important;
            margin-bottom: 2rem !important;
            border: 1px solid rgba(255, 255, 255, 0.6) !important;
            box-shadow: 0 8px 32px rgba(0, 30, 60, 0.15) !important;
        }}
        
        [data-testid="stSidebar"] {{
            background: rgba(255, 255, 255, 0.75) !important;
            backdrop-filter: blur(16px);
            border-right: 1px solid rgba(255, 255, 255, 0.5);
        }}
        
        div[data-testid="stExpander"], div[data-testid="stMetric"], .stTextArea textarea, [data-testid="stFileUploader"] {{
            background: rgba(255, 255, 255, 0.85) !important;
            border: 1px solid rgba(200, 220, 235, 0.8) !important;
            border-radius: 12px !important;
            box-shadow: 0 2px 10px rgba(0, 0, 0, 0.05);
        }}
        @media (max-width: 768px) {{
            .block-container {{
                padding: 1rem 0.8rem !important;
                margin-top: 0.5rem !important;
                margin-bottom: 0.5rem !important;
                border-radius: 12px !important;
            }}
        }}
        </style>
        """,
        unsafe_allow_html=True
    )
set_bg_image("assets/bg_molecules.avif")
st.title("DNA and Biophysical Analyser")
mode, modules = render_sidebar()
wt_data, sample_data = render_inputs(mode) 
if "analysis_active" not in st.session_state:
    st.session_state["analysis_active"] = False
if st.button("Run analysis", type="primary", use_container_width=True):
    st.session_state["analysis_active"] = True
if st.session_state["analysis_active"]:
    st.write(wt_data, sample_data)
    if mode == "Single sequence" and wt_data:
        seq_id, dna_seq = next(iter(wt_data.items()))
        render_single_view(seq_id, dna_seq, modules)
    elif mode == "Compare (WT Vs Sample)":
        render_compare_view(wt_data, sample_data, modules)
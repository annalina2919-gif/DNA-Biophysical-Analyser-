import streamlit as st
SINGLE_MODULES = [
    "Protein",
    "Hydropathy",
    "Thermodynamics (Tm)",
    "Isoelectric point (pI)",
    "3D Model"
]
COMPARISON_ONLY_MODULES = [
    "Sequence compatibility",
    "3D Structural Comparison",
    "Mutation detection",
    "Biophysical deltas & misfolding risk",
]
def render_sidebar()->tuple[str, list[str]]:
    st.sidebar.header("Analysis settings")
    st.sidebar.caption(
        "**Educational Prototype:**Built for academic purposes and biophysical modeling only.",
    )
    mode = st.sidebar.radio(
        "Analysis mode",
        ["Single sequence", "Compare (WT Vs Sample)"],
    )
    if mode == "Compare (WT Vs Sample)":
        base_modules = [m for m in SINGLE_MODULES if m != "3D Model"]
        available_modules = SINGLE_MODULES + COMPARISON_ONLY_MODULES
        default_modules = ["Sequence compatibility", "Mutation detection"]
    else:
        available_modules = SINGLE_MODULES
        default_modules = ["Protein", "Hydropathy"]
    modules = st.sidebar.multiselect(
        "Modules",
        available_modules,
        default = default_modules
    )
    return mode, modules

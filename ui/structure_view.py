import streamlit as st
import py3Dmol
import streamlit.components.v1 as components
from src.bio_physics import predict_3d_structure
def render_3D_structure(
    protein_seq : str,
    protein_label: str,
    mutated_positions: list[int]|None = None,
    risk_verdict: str | None = None,
    fallback_label: str | None = None,
    viewer_width: int | str  = "100%",
    prefix: str = "single",
):
    st.subheader("3D Molecular Structure and Mutation Mapping.")
    uniprot_id = None
    if "(" in protein_label and ")" in protein_label:
        uniprot_id = protein_label.split("(")[-1].split(")")[0].strip()
    fallback_id = None
    if fallback_label and "(" in fallback_label and ")" in fallback_label:
        fallback_id = fallback_label.split("(")[-1].split(")")[0].strip()
    with st.spinner("Loading / Predicting 3D atomic structure..."):
        try:
            pdb_data, source = predict_3d_structure(
                protein_seq,
                uniprot_id=uniprot_id,
                fallback_uniprot_id=fallback_id,
            )
        except RuntimeError as e:
            st.warning(str(e))
            return""
    st.caption(f"3D Source: **{source}**")
    if risk_verdict:
        st.info(f"**Biophysical Misfolding Assessment:**{risk_verdict}")
    auto_spin = st.toggle("Autorotate 3D structure", value=True, key=f"{prefix}_spin_{protein_label}")
    view = py3Dmol.view(width=viewer_width, height=380)
    view.addModel(pdb_data, "pdb")
    view.setStyle({"cartoon": {"color": "#0284c7"}})
    if mutated_positions:
        view.addStyle(
            {"resi": mutated_positions},
            {
                "cartoon": {"color": "#FF2B2B"},
                "sphere": {"color": "#FF2B2B", "radius": 1.8}
            }
        )
        st.error(f"Mutated positions highlighted in red (residue index):{','.join(map(str, mutated_positions))}")
    view.zoomTo()
    view.zoom(0.85)
    if auto_spin:
        view.spin(True)
    else:
        view.spin(False)
    raw_html = view.write_html()
    custom_3d_html = f"""
        <div style="background-color: #fdf2f8; border-radius: 14px; padding: 8px; border: 1px solid #fbcfe8;">
            {raw_html.replace("background-color: black", "background-color: #fdf2f8").replace("#000000", "#fdf2f8")}
        </div>
        """
    components.html(custom_3d_html, height=410)
    st.download_button(
        label="Download 3D Structure (.pdb)",
        data=pdb_data or "",
        file_name=f"{uniprot_id or 'mutant_model'}.pdb",
        mime="chemical/x-pdb",
        key=f"{prefix}_pdb_dl_{protein_label}",
    )
    return custom_3d_html

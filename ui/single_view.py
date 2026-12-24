import streamlit as st
import plotly.graph_objs as go
from ui.structure_view import render_3D_structure
import requests
from src.bio_utils import (
    clean_dna_sequence,
    dna_transcription_to_rna,
    mrna_translation_to_protein,
)
from src.bio_physics import (
    calculate_pi,
    calculate_tm,
    protein_hydrophobicity,
    identify_protein,
    protein_extraction,
    charge_profile
)
def render_single_view(seq_id: str, dna_seq: str, modules: list[str], prefix: str = "single"):
    hydro_html = ""
    pi_html = ""
    model_3d_html = ""
    clean_dna = clean_dna_sequence(dna_seq)
    if not clean_dna:
        st.error("Empty or invalid DNA sequence.")
        return
    raw_protein_list = mrna_translation_to_protein(dna_transcription_to_rna(clean_dna))
    raw_protein_seq = raw_protein_list[0] if raw_protein_list else ""
    info = seq_id
    proteins = protein_extraction(raw_protein_seq)
    if not proteins and raw_protein_seq:
        proteins = [raw_protein_seq]
    if len(proteins) > 1:
        protein_seq =st.selectbox("Select Open Reading Frame (ORF)", proteins)
    else:
        protein_seq = proteins[0] if proteins else ""
    st.subheader(f"Analysis Report: {seq_id}")
    with st.container(border=True):
        c1, c2, c3 = st.columns(3)
        with c1:
            st.metric("Sequence Length", f"{len(clean_dna)}bp")
        with c2:
            if "Thermodynamics (Tm)" in modules:
                tm = calculate_tm(clean_dna)
                st.metric("Melting Temp (Tm)", f"{tm:.1f}°C")
            else:
                st.metric("Melting Temp (Tm)", "Not selected")
        with c3:
            if "Isoelectric point (pI)" in modules and protein_seq:
                pi = calculate_pi(protein_seq)
                st.metric("Isoelectric Point (pI)", f"{pi:.2f}")
            else:
                st.metric("Isoelectric Point (pI)", "N/A")
    if "Protein" in modules:
        if not protein_seq:
           st.warning("No valid protein sequence .")
        else:
            try:
                info = identify_protein(protein_seq)
                st.info(f"Protein name: {info}")
            except requests.RequestException:
                st.warning("UniProt lookup unavailable (offline or unrecognized sequence).")
            with st.expander("View Amino Acid Sequence"):
                st.code(protein_seq, language=None)
    if "Hydropathy" in modules:
        if protein_seq:
            scores = protein_hydrophobicity(protein_seq)
            fig = go.Figure()
            fig.add_trace(go.Scatter(y=scores, mode="lines", name="Hydropathy", fill="tozeroy"))
            fig.add_hline(y=0, line_dash="dash")
            fig.update_layout(
                title="Kyte & Doolittle Hydropathy Profile",
                xaxis_title="Residue Position",
                yaxis_title="Hydropathy Score",
                margin=dict(l=30, r=15, t=45, b=35),
                height=330
            )
            st.plotly_chart(fig, use_container_width=True, key=f"{prefix}hydro_{seq_id}")
            hydro_html = fig.to_html(full_html=False, include_plotlyjs=True)

        ph_vals, charges = charge_profile(protein_seq)
        fig_pi = go.Figure()
        fig_pi.add_hline(y=0, line_dash="dash")
        fig_pi.add_vline(x=7.4, line_dash="dot", annotation_text="Blood pH(7.4)")
        fig_pi.add_trace(go.Scatter(x=ph_vals, y=charges, mode="lines", name="Net Charge Q(pH)"))
        fig_pi.update_layout(
            title="Net Charge Q(pH) & Isoelectric Point Profile",
            xaxis_title="pH",
            yaxis_title="Net Charge",
            margin=dict(l=30, r=15, t=45, b=35),
            height=330
        )
        st.plotly_chart(fig_pi, use_container_width=True, key=f"{prefix}pi_{seq_id}s")
        pi_html = fig_pi.to_html(full_html=False, include_plotlyjs=False)
    if "3D Model" in modules and protein_seq:
        detected_name = identify_protein(protein_seq)
        model_3d_html = render_3D_structure(protein_seq, detected_name, prefix=prefix)
    if prefix == "single":
        st.divider()
        st.subheader("Complete Laboratory Biophysical Report")
        tm_str = f"{tm: .2f} °C" if "Thermodynamics (Tm)" in modules else "Not selected"
        pi_str = f"{pi: .2f} " if ("Isoelectric point (pI)" in modules and protein_seq) else "N/A"
        if protein_seq:
            hydro_scores = protein_hydrophobicity(protein_seq)
            mean_gravy = f"{sum(hydro_scores)/len(hydro_scores):.3f}"
        else:
            mean_gravy = "N/A"
        single_html_report = f"""<!DOCTYPE html>
    <html>
    <head>
    <meta charset="utf-8">
     <style>
  body {{
    font-family: 'Segoe UI', Arial, sans-serif;
    margin: 40px;
    background-color: #fdf2f8;
    background-image:
      radial-gradient(circle at 12% 15%, rgba(76, 201, 240, 0.45) 0%, transparent 45%),
      radial-gradient(circle at 88% 20%, rgba(244, 114, 182, 0.50) 0%, transparent 48%),
      radial-gradient(circle at 75% 85%, rgba(251, 113, 133, 0.45) 0%, transparent 45%),
      radial-gradient(circle at 20% 80%, rgba(165, 243, 252, 0.45) 0%, transparent 45%);
    background-attachment: fixed;
    color: #2b2d42;
  }}
  .card {{
    background: rgba(255, 255, 255, 0.88);
    backdrop-filter: blur(12px);
    padding: 26px;
    border-radius: 16px;
    border: 1px solid rgba(244, 114, 182, 0.35);
    box-shadow: 0 8px 28px rgba(219, 39, 119, 0.08);
    margin-bottom: 25px;
  }}
  h1 {{
    color: #1e293b;
    border-bottom: 3px solid #ec4899;
    padding-bottom: 10px;
    margin-top: 0;
  }}
  h2 {{
    color: #be185d;
    margin-top: 0;
  }}
  .compare-grid {{ display: grid; grid-template-columns: 1fr 1fr; gap: 20px; }}
  .side-panel {{
    background: linear-gradient(180deg, #ffffff 0%, #fff5f8 100%);
    border: 1px solid #fbcfe8;
    border-radius: 12px;
    padding: 18px;
  }}
  .side-title-wt, .title-cyan {{
    color: #0284c7;
    border-bottom: 2px solid #38bdf8;
    padding-bottom: 6px;
    margin-top: 0;
  }}
  .side-title-sample, .title-pink {{
    color: #db2777;
    border-bottom: 2px solid #f472b6;
    padding-bottom: 6px;
    margin-top: 0;
  }}
  .metrics {{ display: flex; gap: 12px; flex-wrap: wrap; margin-bottom: 15px; }}
  .metric-box {{
    flex: 1;
    min-width: 120px;
    background: #ffffff;
    border: 1px solid #f9a8d4;
    padding: 12px;
    border-radius: 10px;
    text-align: center;
    box-shadow: 0 2px 8px rgba(236, 72, 153, 0.06);
  }}
  .m-cyan {{ border-top: 4px solid #0ea5e9; }}
  .m-pink {{ border-top: 4px solid #ec4899; }}
  .m-mint {{ border-top: 4px solid #10b981; }}
  .verdict-banner {{
    background: linear-gradient(90deg, #fce7f3 0%, #ffe4e6 100%);
    border-left: 5px solid #db2777;
    color: #831843;
    padding: 15px 18px;
    border-radius: 8px;
    font-weight: bold;
  }}
  code {{
    word-break: break-all;
    font-size: 12px;
    background: #fdf2f8;
    color: #4a044e;
    border: 1px solid #fbcfe8;
    padding: 10px;
    display: block;
    border-radius: 8px;
    max-height: 110px;
    overflow-y: auto;
  }}
  @media (max-width: 800px) {{ .compare-grid {{ grid-template-columns: 1fr; }} }}
  @media print {{
    body {{ background: white !important; margin: 15px; }}
    .card, .side-panel, .metric-box {{ box-shadow: none !important; backdrop-filter: none !important; }}
  }}
</style>
    </head>
    <body>
      <div class="card">
        <h1>Biophysical & Genomic Lab Report<h1>
        <p><strong>Sample / Sequence ID:</strong> {seq_id}</p>
        <p><strong>Identified Protein:</strong> {info}</p>
      </div>
      <div class="card">
        <h2>1. Biophysical & Thermodynamic Metrics</h2>
        <div class="metrics">
          <div class="metric-box"><strong>DNA Length</strong><br>{len(clean_dna)} bp</div>
          <div class="metric-box"><strong>Protein Length</strong><br>{len(protein_seq)} aa</div>
          <div class="metric-box"><strong>Melting Temperature (Tm)</strong><br>{tm_str}</div>
          <div class="metric-box"><strong>Isoelectric Point (pI)</strong><br>{pi_str}</div>
          <div class="metric-box"><strong>Hydropathy</strong><br>{mean_gravy}</div>
        </div>
        <h3>Translated Protein Sequence (ORF)</h3>
        <code>{protein_seq if protein_seq else "None"}</code>
      </div>
      {f'<div class="card"><h2>2. Biophysical Profiles</h2>{hydro_html}{pi_html}</div>' if hydro_html or pi_html else ''}
      {f'<div class="card"><h2>3. Interactive 3D Molecular Structural</h2>{model_3d_html}</div>' if model_3d_html else ''}
    </body>
    </html>"""
        st.download_button(
            label="Download Complete Interactive Lab Report (.html)",
            data=single_html_report,
            file_name=f"{seq_id}_biophysical_report.html",
            mime="text/html",
            use_container_width=True,
            key=f"{prefix}_download_{seq_id}",
        )
import streamlit as st
import plotly.graph_objs as go
from src.mutation_detector import (
    mutation_detector,
    misfolding_risk_assessing,
    biophysical_deltas
)
from src.bio_utils import (
    clean_dna_sequence,
    sequence_compatibility
)
from ui.single_view import render_single_view
from src.bio_physics import charge_profile, identify_protein
from ui.structure_view import render_3D_structure
from src.mutation_detector import get_mutated_positions
def render_compare_view(wt_data: dict|None, sample_data: dict|None, modules: list[str]):
    wt_3d_html = ""
    sample_3d_html = ""
    hydro_html = ""
    pi_html = ""
    risk = "No biophysical risk detected"
    if not wt_data or not sample_data :
        st.warning("Please provide necessary data to run analysis")
        return
    wt_id, wt_seq = next(iter(wt_data.items()))
    sample_id, sample_seq = next(iter(sample_data.items()))
    col_wt, col_sample = st.columns(2)
    single_modules = [m for m in modules if m != "3D Model"]
    with col_wt:
        render_single_view(wt_id, wt_seq, single_modules, prefix="wt")
    with col_sample:
        render_single_view(sample_id, sample_seq, single_modules, prefix="sample")
    st.divider()
    st.header("Comparative Analysis Report")
    clean_wt = clean_dna_sequence(wt_seq)
    clean_sample = clean_dna_sequence(sample_seq)
    try:
        mut_res = mutation_detector(clean_wt, clean_sample)
    except ValueError as e:
        st.warning(f"Cannot run a proper test: {e} (Please ensure sequences encode a valid protein>=50 aa).")
        return
    if "Sequence compatibility" in modules:
        score = sequence_compatibility(wt_seq, sample_seq)
        st.metric("Sequence compatibility", f"{score:.1f}%")
    if "Mutation detection" in modules:
        with st.container(border=True):
            st.header("Mutation Detection")
            col_dna, col_prot = st.columns(2)
            with col_dna:
                st.write("Mutation type:", mut_res["Type"])
                st.write( "Mutation position in the DNA:", mut_res["Mutation position in the DNA"] )
            with col_prot:
                st.write("Mutation type:", mut_res["Type"])
                st.write( "Mutation position in the protein:", mut_res["Mutation position in the protein"])
    if any(m in modules for m in ["Biophysical deltas & misfolding risk", "Hydropathy", "Isoelectric point (pI)"]):
        healthy_str = mut_res["Healthy_prot"]
        sample_str = mut_res["Sample_prot"]
        deltas = biophysical_deltas(clean_wt, clean_sample, healthy_str, sample_str)
        risk = misfolding_risk_assessing(healthy_str, sample_str, deltas["delta_pi"])
        ph_wt, q_wt = charge_profile(healthy_str)
        ph_sample, q_sample = charge_profile(sample_str)
        with st.container(border=True):
            c1, c2 = st.columns(2)
            with c1:
                st.metric("Sample Tm(°C)", f"{deltas['tm_sample']}°C", delta=deltas["delta_tm"])
            with c2:
                st.metric("Sample pI", f"{deltas['pi_sample']}", delta=deltas["delta_pi"])
        if "Critical" in risk or "High" in risk:
            st.error(risk)
        elif "Moderate" in risk:
            st.warning(risk)
        else:
            st.success(risk)
        fig = go.Figure()
        fig.add_trace(go.Scatter(
            y=deltas["hydro_wt"],
            name="Wild Type (WT)",
            line=dict(color="#0284c7", width=3)
        ))
        fig.add_trace(go.Scatter(
            y=deltas["hydro_sample"],
            name="Patient Sample",
            line=dict(color="#ec4899", width=3, dash="dash")
        ))
        fig.update_layout(
            title="Superimposed Hydropathy Profile (WT vs Sample)",
            xaxis_title="Residue Position",
            yaxis_title="Hydropathy Score",
            margin=dict(l=30, r=15, t=45, b=35),
            height=340
        )
        st.plotly_chart(fig, use_container_width=True)
        fig_pi = go.Figure()
        fig_pi.add_trace(go.Scatter(
            x=ph_wt,
            y=q_wt,
            name="Wild Type (WT)",
            line=dict(color="#0284c7", width=3)
        ))
        fig_pi.add_trace(go.Scatter(
            x=ph_sample,
            y=q_sample,
            name="Patient Sample",
            line=dict(color="#ec4899", width=3, dash="dash")
        ))
        fig_pi.add_hline(y=0, line_dash="dot", line_color="#64748b")
        fig_pi.update_layout(
            title="Superimposed Net Charge Q(pH) Profile (WT vs Sample)",
            xaxis_title="pH",
            yaxis_title="Net Charge",
            margin=dict(l=30, r=15, t=45, b=35),
            height=340
        )
        st.plotly_chart(fig_pi, use_container_width=True)
        hydro_html = fig.to_html(full_html=False, include_plotlyjs=True)
        pi_html = fig_pi.to_html(full_html=False, include_plotlyjs=False)
    if "3D Model" in modules or "3D Structural Comparison" in modules:
        healthy_str = mut_res["Healthy_prot"]
        sample_str = mut_res["Sample_prot"]
        wt_name = identify_protein(healthy_str)
        sample_name = identify_protein(sample_str)
        mutated_pos = get_mutated_positions(healthy_str, sample_str)
        st.divider()
        st.subheader("3D Comparative Structural Analysis")
        col_3d_wt, col_3d_sample = st.columns(2)
        with col_3d_wt:
            st.markdown("**Wild Type (Reference)**")
            wt_3d_html = render_3D_structure(
                protein_seq=healthy_str,
                protein_label=wt_name,
                prefix="wt",
            )
        with col_3d_sample:
            st.markdown("**Patient Sample**")
            sample_3d_html = render_3D_structure(
                protein_seq=sample_str,
                protein_label=sample_name,
                mutated_positions=mutated_pos,
                risk_verdict=risk,
                fallback_label=wt_name,
                prefix="sample",
            )

    st.divider()
    st.subheader("Complete Comparative Lab Report")
    wt_prot = mut_res.get("Healthy_prot", "")
    sample_prot = mut_res.get("Sample_prot", "")
    comp_score = sequence_compatibility(wt_seq, sample_seq)
    mut_type = mut_res.get("Type", "None")
    mut_dna_pos = mut_res.get("Mutation position in the DNA", "N/A")
    mut_prot_pos = mut_res.get("Mutation position in the protein", "N/A")
    full_html_report = f"""<!DOCTYPE html>
    <html>
    <head>
    <meta charset="utf-8">
    <title>{wt_id} vs {sample_id} - Comparative Biophysical Report</title>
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
        <h1>🧬 Comparative Biophysical & Structural Lab Report</h1>
        <div class="verdict-banner">Biophysical Risk & Mutation Assessment: {risk}</div>
      </div>

      <div class="card">
        <h2>1. Side-by-Side Sequence & Metrics Confrontation</h2>
        <div class="compare-grid">

          <div class="side-panel">
            <h3 class="side-title-wt">Wild-Type (Reference): {wt_id}</h3>
            <div class="metrics">
              <div class="metric-box"><strong>DNA Length</strong><br>{len(clean_wt)} bp</div>
              <div class="metric-box"><strong>Protein Length</strong><br>{len(wt_prot)} aa</div>
            </div>
            <p><strong>Translated Protein (ORF):</strong></p>
            <code>{wt_prot}</code>
            <p><strong>Nucleotide Sequence:</strong></p>
            <code>{clean_wt}</code>
          </div>

          <div class="side-panel">
            <h3 class="side-title-sample">Patient Sample: {sample_id}</h3>
            <div class="metrics">
              <div class="metric-box"><strong>DNA Length</strong><br>{len(clean_sample)} bp</div>
              <div class="metric-box"><strong>Protein Length</strong><br>{len(sample_prot)} aa</div>
            </div>
            <p><strong>Translated Protein (ORF):</strong></p>
            <code>{sample_prot}</code>
            <p><strong>Nucleotide Sequence:</strong></p>
            <code>{clean_sample}</code>
          </div>
        </div>
        <div class="metrics" style="margin-top: 18px;">
          <div class="metric-box m-mint"><strong>Sequence Compatibility</strong><br>{comp_score:.1f}%</div>
          <div class="metric-box m-pink"><strong>Mutation Type</strong><br>{mut_type}</div>
          <div class="metric-box m-cyan"><strong>DNA Position</strong><br>{mut_dna_pos}</div>
          <div class="metric-box m-pink"><strong>Protein Position</strong><br>{mut_prot_pos}</div>
        </div>
      </div>
      {f'''<div class="card">
        <h2>2. Superimposed Biophysical Profiles (WT vs Sample)</h2>
        {hydro_html}
        {pi_html}
      </div>''' if hydro_html or pi_html else ''}

      {f'''<div class="card">
        <h2>3. Side-by-Side Interactive 3D Structures</h2>
        <div class="compare-grid">
          <div class="side-panel">
            <h3 class="side-title-wt">Wild-Type 3D Model</h3>
            {wt_3d_html}
          </div>
          <div class="side-panel">
            <h3 class="side-title-sample">Patient Sample 3D Model</h3>
            {sample_3d_html}
          </div>
        </div>
      </div>''' if wt_3d_html or sample_3d_html else ''}

    </body>
    </html>"""

    st.download_button(
        label="📦 Download Complete Comparative Lab Report (.html)",
        data=full_html_report,
        file_name=f"{wt_id}_vs_{sample_id}_comparative_report.html",
        mime="text/html",
        use_container_width=True,
    )
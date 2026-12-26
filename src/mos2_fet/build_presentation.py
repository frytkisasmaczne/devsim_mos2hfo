#!/usr/bin/env python3
"""
Build a self-contained HTML slide deck for the MoS2 FET DEVSIM study.

All figures are DEVSIM-generated PNGs embedded as base64 data URIs so the
resulting ``mos2_fet_presentation.html`` is a single portable file.

Usage:
    python build_presentation.py
"""

import base64
import json
import os

from mos2_fet.mos2_fet_devsim import OUTPUT_DIR, ASSETS_DIR


def _b64(path: str) -> str:
    with open(path, "rb") as fh:
        return base64.b64encode(fh.read()).decode("ascii")


def _img(path: str, alt: str, cls: str = "fig") -> str:
    if not os.path.exists(path):
        return f'<div class="missing">[missing figure: {path}]</div>'
    return f'<img class="{cls}" alt="{alt}" src="data:image/png;base64,{_b64(path)}">'


def build() -> str:
    # --- Load the frozen baseline for the parameter table ---
    with open(os.path.join(ASSETS_DIR, "comsol_devsim_baseline.json"), "r", encoding="utf-8") as fh:
        base = json.load(fh)
    geom = base["1_geometry_and_dimensions"]
    mat = base["2_material_constants"]

    # --- Load vdW contact parameters if present ---
    vdw = {}
    vdw_path = os.path.join(ASSETS_DIR, "vdw_contact_parameters.json")
    if os.path.exists(vdw_path):
        with open(vdw_path, "r", encoding="utf-8") as fh:
            vdw = json.load(fh)

    geom_img = _img(os.path.join(OUTPUT_DIR, "mos2_fet_geometry.png"), "DEVSIM device geometry and mesh")
    idvg_img = _img(os.path.join(OUTPUT_DIR, "mos2_fet_idvg.png"), "Transfer characteristics I_D-V_GS")
    idvd_img = _img(os.path.join(OUTPUT_DIR, "mos2_fet_idvd.png"), "Output characteristics I_D-V_DS")
    rc_img = _img(os.path.join(OUTPUT_DIR, "mos2_fet_rc_comparison.png"), "Contact resistance comparison")
    compact_img = _img(os.path.join(OUTPUT_DIR, "mos2_fet_compact_comparison.png"), "Compact model comparison")
    comsol_img = _img(os.path.join(OUTPUT_DIR, "mos2_fet_comsol_vs_devsim.png"), "COMSOL vs DEVSIM comparison")

    slides = []

    # ---- Slide 1: Title ----
    slides.append(f"""
    <section class="title-slide">
      <div class="kicker">2D Materials Device Simulation</div>
      <h1>Atomistic-to-Continuum Modeling of a<br>10&nbsp;nm Monolayer MoS<sub>2</sub> FET</h1>
      <p class="subtitle">van der Waals contact physics (ASE) coupled to a DEVSIM finite-volume<br>
      drift-diffusion device solver, benchmarked against a COMSOL reference</p>
      <div class="meta">
        <span>DEVSIM 2D FVM</span><span>ASE 3.29</span><span>Python 3.14</span><span>300&nbsp;K</span>
      </div>
    </section>""")

    # ---- Slide 2: Outline ----
    slides.append("""
    <section>
      <h2>Outline</h2>
      <ol class="outline">
        <li>Motivation &amp; device architecture</li>
        <li>Geometry, mesh &amp; material stack</li>
        <li>Governing physics &amp; numerical method</li>
        <li>van der Waals contact model (ASE &rarr; DEVSIM)</li>
        <li>Transfer &amp; output characteristics</li>
        <li>Contact-resistance &amp; compact-model benchmarks</li>
        <li>COMSOL-versus-DEVSIM validation</li>
        <li>Figures of merit &amp; conclusions</li>
      </ol>
    </section>""")

    # ---- Slide 3: Motivation ----
    slides.append("""
    <section>
      <h2>Motivation</h2>
      <div class="two-col">
        <div>
          <h3>Why monolayer MoS<sub>2</sub>?</h3>
          <ul>
            <li>~2.4&nbsp;eV direct band gap &rarr; low off-state leakage</li>
            <li>0.7&nbsp;nm body thickness &rarr; superior electrostatic gate control</li>
            <li>Immunity to short-channel effects at the 10&nbsp;nm node</li>
          </ul>
        </div>
        <div>
          <h3>Why this workflow?</h3>
          <ul>
            <li>Contacts dominate 2D-FET performance</li>
            <li>Atomistic vdW gap &rarr; continuum <i>R</i><sub>c</sub>, &Phi;<sub>SB</sub></li>
            <li>Open-source, reproducible, scriptable stack</li>
          </ul>
        </div>
      </div>
      <div class="callout">Goal: a defensible, fully open-source COMSOL-versus-DEVSIM comparison for a 10&nbsp;nm MoS<sub>2</sub> FET.</div>
    </section>""")

    # ---- Slide 4: Geometry ----
    slides.append(f"""
    <section>
      <h2>Device Geometry &amp; Finite-Volume Mesh</h2>
      <div class="fig-row">
        <div class="fig-wrap">{geom_img}</div>
        <div class="fig-side">
          <table class="kv">
            <tr><td>Channel length</td><td>{geom['L_ch_nm']:.0f} nm</td></tr>
            <tr><td>S/D extension</td><td>{geom['L_c_nm']:.0f} nm</td></tr>
            <tr><td>MoS<sub>2</sub> thickness</td><td>{geom['t_ch_nm']} nm</td></tr>
            <tr><td>SiO<sub>2</sub> gate oxide</td><td>{geom['t_ox_nm']:.0f} nm</td></tr>
            <tr><td>SiO<sub>2</sub> buried oxide</td><td>{geom['t_box_nm']:.0f} nm</td></tr>
            <tr><td>Total span</td><td>{geom['total_channel_span_nm']:.0f} nm</td></tr>
          </table>
          <p class="note">Three synchronized panels: full cross-section, zoomed channel stack, and source-injection boundary detail. Voronoi-dual triangular FVM mesh with contact nodes highlighted.</p>
        </div>
      </div>
    </section>""")

    # ---- Slide 5: Material stack ----
    slides.append(f"""
    <section>
      <h2>Material Stack &amp; Parameters</h2>
      <div class="two-col">
        <div>
          <h3>Dielectrics</h3>
          <table class="kv">
            <tr><td>SiO<sub>2</sub> (top gate)</td><td>&kappa; = {mat['kappa_ox_SiO2']}</td></tr>
            <tr><td>SiO<sub>2</sub> (BOX)</td><td>&kappa; = {mat['kappa_box_SiO2']}</td></tr>
            <tr><td>MoS<sub>2</sub> (out-of-plane)</td><td>&kappa; = {mat['kappa_ch_MoS2']:.0f}</td></tr>
          </table>
        </div>
        <div>
          <h3>Semiconductor</h3>
          <table class="kv">
            <tr><td>Band gap</td><td>2.4 eV</td></tr>
            <tr><td>Electron affinity</td><td>4.0 eV (tuned)</td></tr>
            <tr><td>Mobility &mu;<sub>n</sub></td><td>{mat['mu_n_cm2_Vs']:.0f} cm&sup2;/(V&middot;s)</td></tr>
            <tr><td>Sheet doping</td><td>{mat['sheet_doping_cm2']:.3g} cm&#8315;&sup2;</td></tr>
            <tr><td>Equiv. N<sub>D</sub></td><td>{mat['equivalent_volumetric_doping_cm3']:.3g} cm&#8315;&sup3;</td></tr>
            <tr><td>Effective mass</td><td>{mat['effective_mass_m0']} m<sub>0</sub></td></tr>
          </table>
        </div>
      </div>
      <p class="note">Defaults aligned to Pelagalli 2020 (1L MoS<sub>2</sub>): &mu;<sub>n</sub> = 6 cm&sup2;/(V&middot;s), N<sub>D</sub> = 1.0&times;10&sup1;&#8312; cm&#8315;&sup3;, &chi; = 4.0 eV (tuned), E<sub>g</sub> = 2.4 eV, &kappa; = 4.3.</p>
    </section>""")

    # ---- Slide 6: Physics ----
    slides.append("""
    <section>
      <h2>Governing Physics</h2>
      <div class="eq-grid">
        <div class="eq-card">
          <div class="eq-title">Poisson (electrostatics)</div>
          <div class="eq">$$\\nabla\\cdot(\\varepsilon\\nabla\\phi) = -\\rho$$</div>
        </div>
        <div class="eq-card">
          <div class="eq-title">Scharfetter&ndash;Gummel continuity</div>
          <div class="eq">$$\\nabla\\cdot\\mathbf{J}_n = 0,\\quad \\mathbf{J}_n = q\\mu_n n\\mathbf{E} + q D_n\\nabla n$$</div>
        </div>
        <div class="eq-card">
          <div class="eq-title">2D carrier statistics</div>
          <div class="eq">$$n_s = N_{2D}\\,\\mathcal{F}\\!\\left(\\frac{E_F - E_c}{k_BT}\\right)$$</div>
        </div>
        <div class="eq-card">
          <div class="eq-title">Velocity saturation (Caughey&ndash;Thomas)</div>
          <div class="eq">$$\\mu_{\\mathrm{eff}} = \\frac{\\mu_0}{\\sqrt{1+(\\mu_0 E/v_{\\mathrm{sat}})^2}}$$</div>
        </div>
      </div>
      <p class="note">Coupled 2D Poisson + electron drift-diffusion on a Voronoi finite-volume mesh, with optional 2D Fermi&ndash;Dirac quantum capacitance, vertical-field mobility degradation, and self-consistent circuit-coupled contact resistance.</p>
    </section>""")

    # ---- Slide 7: vdW contact model ----
    vdw_rows = ""
    if vdw:
        def g(*keys, default="&mdash;"):
            for k in keys:
                if k in vdw:
                    return vdw[k]
            return default
        vdw_rows = f"""
          <table class="kv">
            <tr><td>Contact metal</td><td>{g('metal', 'contact_metal')}</td></tr>
            <tr><td>Equilibrium vdW gap</td><td>{g('vdw_gap_angstrom', 'vdw_gap_A', 'equilibrium_gap_angstrom')} &Aring;</td></tr>
            <tr><td>Binding energy</td><td>{g('binding_energy_meV_per_atom', 'binding_energy_meV_atom')} meV/atom</td></tr>
            <tr><td>Schottky barrier</td><td>{g('schottky_barrier_eV')} eV</td></tr>
            <tr><td>WKB transmission</td><td>{g('wkb_transmission', 'wkb_T')}</td></tr>
            <tr><td>Contact velocity</td><td>{g('contact_velocity_cm_s')} cm/s</td></tr>
            <tr><td>Transfer length</td><td>{g('transfer_length_nm')} nm</td></tr>
            <tr><td>R<sub>c</sub> (TLM)</td><td>{g('rc_tlm_ohm_um', 'rc_tlm_Ohm_um')} &Omega;&middot;&mu;m</td></tr>
          </table>"""
    slides.append(f"""
    <section>
      <h2>van der Waals Contact Model</h2>
      <div class="two-col">
        <div>
          <h3>ASE atomistic stage</h3>
          <ul>
            <li>Builds MoS<sub>2</sub> monolayer + metal (0001) slab</li>
            <li>Lennard-Jones gap scan &rarr; equilibrium separation &amp; binding energy</li>
            <li>1D WKB barrier &rarr; tunneling transmission</li>
          </ul>
          <h3>Continuum hand-off</h3>
          <ul>
            <li>Exports <code>vdw_contact_parameters.json</code></li>
            <li>DEVSIM ingests via <code>--vdw-contact-file</code></li>
          </ul>
        </div>
        <div>
          <h3>Exported parameters (Bi (0001))</h3>
          {vdw_rows}
        </div>
      </div>
    </section>""")

    # ---- Slide 8: Transfer characteristics ----
    slides.append(f"""
    <section>
      <h2>Transfer Characteristics &mdash; I<sub>D</sub>&ndash;V<sub>GS</sub></h2>
      <div class="fig-row">
        <div class="fig-wrap">{idvg_img}</div>
        <div class="fig-side">
          <div class="stat"><span class="stat-v">126.7</span><span class="stat-l">&mu;A/&mu;m &nbsp;I<sub>on</sub></span></div>
          <div class="stat"><span class="stat-v">9.9&times;10&#8315;&#8312;</span><span class="stat-l">&mu;A/&mu;m &nbsp;I<sub>off</sub></span></div>
          <div class="stat"><span class="stat-v">1.3&times;10&#8313;</span><span class="stat-l">I<sub>on</sub>/I<sub>off</sub></span></div>
          <div class="stat"><span class="stat-v">59.98</span><span class="stat-l">mV/dec &nbsp;SS</span></div>
          <div class="stat"><span class="stat-v">202.9</span><span class="stat-l">&mu;S/&mu;m &nbsp;peak g<sub>m</sub></span></div>
        </div>
      </div>
      <p class="note">Near-ideal subthreshold swing (59.98 mV/dec at 300 K) confirms excellent gate electrostatic control of the 0.7 nm monolayer channel.</p>
    </section>""")

    # ---- Slide 9: Output characteristics ----
    slides.append(f"""
    <section>
      <h2>Output Characteristics &mdash; I<sub>D</sub>&ndash;V<sub>DS</sub></h2>
      <div class="fig-row">
        <div class="fig-wrap">{idvd_img}</div>
        <div class="fig-side">
          <ul>
            <li>Family of curves for V<sub>GS</sub> = &minus;0.10 &hellip; +0.50 V</li>
            <li>Linear region &rarr; saturation with channel pinch-off</li>
            <li>Peak I<sub>D</sub> &asymp; 80 &mu;A/&mu;m at V<sub>GS</sub> = 0.5 V, V<sub>DS</sub> = 0.5 V</li>
            <li>Adaptive V<sub>DS</sub> continuation with state rollback</li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 10: Rc benchmark ----
    slides.append(f"""
    <section>
      <h2>Contact-Resistance Benchmark</h2>
      <div class="fig-row">
        <div class="fig-wrap">{rc_img}</div>
        <div class="fig-side">
          <h3>Three contact models</h3>
          <ul>
            <li><b>Ideal</b> &mdash; R<sub>c</sub> = 0 (Dirichlet)</li>
            <li><b>Post-processed</b> &mdash; series R<sub>c</sub> applied to I&ndash;V</li>
            <li><b>Self-consistent</b> &mdash; DEVSIM circuit nodes solve R<sub>c</sub> in-loop</li>
          </ul>
          <p class="note">Self-consistent coupling captures the bias-dependent internal node voltages V<sub>source_int</sub>, V<sub>drain_int</sub>.</p>
        </div>
      </div>
    </section>""")

    # ---- Slide 11: Compact model ----
    slides.append(f"""
    <section>
      <h2>Compact-Model Cross-Check</h2>
      <div class="fig-row">
        <div class="fig-wrap">{compact_img}</div>
        <div class="fig-side">
          <ul>
            <li>2D DEVSIM FVM vs 1D Pao&ndash;Sah / contact-screened analytical model</li>
            <li>Independent verification of the numerical solution</li>
            <li>Confirms correct sheet-density &rarr; current scaling</li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 12: COMSOL comparison ----
    slides.append(f"""
    <section>
      <h2>COMSOL-versus-DEVSIM Validation</h2>
      <div class="fig-row">
        <div class="fig-wrap">{comsol_img}</div>
        <div class="fig-side">
          <ul>
            <li>Frozen baseline package: <code>comsol_devsim_baseline.json</code></li>
            <li>Identical geometry, materials, bias points</li>
            <li>Channel profiles &phi;(x), n<sub>s</sub>(x) and terminal currents compared</li>
            <li>Mesh convergence: coarse / medium / fine</li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 13: Mesh convergence ----
    levels = base["4_mesh_policy_and_convergence"]["levels"]
    rows = "".join(
        f"<tr><td>{lv['mesh']}</td><td>{lv['mesh_scale']}</td>"
        f"<td>{lv['solved_nodes']}</td>"
        f"<td>{lv['vds1mV_id_uA_per_um']:.6g}</td>"
        f"<td>{lv['continuity_error']:.2e}</td></tr>"
        for lv in levels
    )
    slides.append(f"""
    <section>
      <h2>Mesh Convergence Study</h2>
      <table class="data">
        <thead><tr><th>Mesh</th><th>Scale</th><th>Solved nodes</th><th>I<sub>D</sub>(1 mV) &mu;A/&mu;m</th><th>Continuity err.</th></tr></thead>
        <tbody>{rows}</tbody>
      </table>
      <p class="note">Medium&rarr;fine relative change in I<sub>D</sub> is {base['4_mesh_policy_and_convergence']['medium_to_fine_rel_diff_id']*100:.3f}% &mdash; the solution is mesh-converged.</p>
    </section>""")

    # ---- Slide 14: Conclusions ----
    slides.append("""
    <section>
      <h2>Conclusions</h2>
      <ul class="conclusions">
        <li>Built a fully open-source atomistic&rarr;continuum MoS<sub>2</sub> FET workflow (ASE &rarr; DEVSIM).</li>
        <li>Near-ideal SS = 59.98 mV/dec and I<sub>on</sub>/I<sub>off</sub> &gt; 10&#8313; at 300 K.</li>
        <li>Contact resistance modeled three ways, including self-consistent circuit coupling.</li>
        <li>Validated against an independent compact model and a frozen COMSOL baseline.</li>
        <li>Mesh-converged, reproducible, and scriptable end-to-end.</li>
      </ul>
      <div class="callout">Next: dispersion-corrected DFT (Quantum ESPRESSO / GPAW) for Fermi-level pinning and the true tunneling barrier shape.</div>
    </section>""")

    body = "\n".join(slides)

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>MoS2 FET DEVSIM Study</title>
<script>
window.MathJax = {{ tex: {{ inlineMath: [['$','$']], displayMath: [['$$','$$']] }}, svg: {{ fontCache: 'global' }} }};
</script>
<script async src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-svg.js"></script>
<style>
  :root {{
    --bg: #0b1020; --panel: #131a2e; --ink: #e8ecf6; --muted: #9aa7c7;
    --accent: #4cc9f0; --accent2: #f72585; --line: #26304d;
  }}
  * {{ box-sizing: border-box; }}
  html, body {{ margin: 0; height: 100%; background: var(--bg); color: var(--ink);
    font-family: 'Segoe UI', system-ui, -apple-system, sans-serif; }}
  .deck {{ height: 100vh; overflow-y: scroll; scroll-snap-type: y mandatory; }}
  section {{ min-height: 100vh; scroll-snap-align: start; padding: 5vh 6vw;
    display: flex; flex-direction: column; justify-content: center; position: relative;
    border-bottom: 1px solid var(--line); }}
  h1 {{ font-size: clamp(1.8rem, 3.4vw, 3.2rem); line-height: 1.15; margin: 0 0 1rem; }}
  h2 {{ font-size: clamp(1.4rem, 2.4vw, 2.2rem); margin: 0 0 1.4rem;
    border-left: 6px solid var(--accent); padding-left: 0.7rem; }}
  h3 {{ color: var(--accent); font-size: 1.05rem; margin: 0.4rem 0 0.6rem; text-transform: uppercase; letter-spacing: .04em; }}
  p, li {{ font-size: clamp(0.95rem, 1.25vw, 1.15rem); line-height: 1.55; color: var(--ink); }}
  ul {{ padding-left: 1.2rem; }}
  li {{ margin: 0.35rem 0; }}
  .title-slide {{ text-align: center; align-items: center; background:
    radial-gradient(1200px 600px at 50% -10%, #1b2a52 0%, var(--bg) 60%); }}
  .kicker {{ color: var(--accent); letter-spacing: .3em; text-transform: uppercase; font-size: .8rem; margin-bottom: 1rem; }}
  .subtitle {{ color: var(--muted); max-width: 60ch; margin: 0 auto 1.6rem; }}
  .meta {{ display: flex; gap: .6rem; flex-wrap: wrap; justify-content: center; }}
  .meta span {{ border: 1px solid var(--line); border-radius: 999px; padding: .35rem .9rem;
    font-size: .85rem; color: var(--muted); background: var(--panel); }}
  .two-col {{ display: grid; grid-template-columns: 1fr 1fr; gap: 2.5rem; }}
  .fig-row {{ display: grid; grid-template-columns: 1.55fr 1fr; gap: 2rem; align-items: center; }}
  .fig-wrap {{ background: #fff; border-radius: 12px; padding: .5rem; box-shadow: 0 10px 40px rgba(0,0,0,.45); }}
  .fig {{ width: 100%; height: auto; display: block; border-radius: 8px; }}
  .fig-side {{ display: flex; flex-direction: column; gap: .6rem; }}
  table.kv {{ width: 100%; border-collapse: collapse; font-size: .95rem; }}
  table.kv td {{ padding: .4rem .5rem; border-bottom: 1px solid var(--line); }}
  table.kv td:first-child {{ color: var(--muted); }}
  table.kv td:last-child {{ text-align: right; font-variant-numeric: tabular-nums; color: var(--accent); }}
  table.data {{ width: 100%; border-collapse: collapse; font-size: 1rem; }}
  table.data th, table.data td {{ padding: .6rem .8rem; border-bottom: 1px solid var(--line); text-align: left; }}
  table.data th {{ color: var(--accent); text-transform: uppercase; font-size: .8rem; letter-spacing: .05em; }}
  table.data td {{ font-variant-numeric: tabular-nums; }}
  .stat {{ display: flex; align-items: baseline; gap: .7rem; background: var(--panel);
    border: 1px solid var(--line); border-radius: 10px; padding: .6rem .9rem; }}
  .stat-v {{ font-size: 1.5rem; font-weight: 700; color: var(--accent); font-variant-numeric: tabular-nums; }}
  .stat-l {{ color: var(--muted); font-size: .9rem; }}
  .note {{ color: var(--muted); font-size: .9rem; margin-top: 1rem; }}
  .callout {{ margin-top: 1.6rem; border-left: 4px solid var(--accent2); background: var(--panel);
    padding: .9rem 1.1rem; border-radius: 0 10px 10px 0; color: var(--ink); }}
  .outline li {{ margin: .5rem 0; }}
  .conclusions li {{ margin: .6rem 0; }}
  .eq-grid {{ display: grid; grid-template-columns: 1fr 1fr; gap: 1.2rem; }}
  .eq-card {{ background: var(--panel); border: 1px solid var(--line); border-radius: 12px; padding: 1rem 1.2rem; }}
  .eq-title {{ color: var(--accent); font-size: .85rem; text-transform: uppercase; letter-spacing: .05em; margin-bottom: .5rem; }}
  .eq {{ font-size: 1.05rem; overflow-x: auto; }}
  .missing {{ color: var(--accent2); border: 1px dashed var(--accent2); padding: 2rem; text-align: center; border-radius: 10px; }}
  @media (max-width: 900px) {{
    .two-col, .fig-row, .eq-grid {{ grid-template-columns: 1fr; }}
  }}
</style>
</head>
<body>
<div class="deck">
{body}
</div>
</body>
</html>"""
    return html


def main():
    html = build()
    out = os.path.join(OUTPUT_DIR, "mos2_fet_presentation.html")
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(html)
    print(f"Presentation written to {out} ({len(html)/1e6:.2f} MB)")


if __name__ == "__main__":
    main()

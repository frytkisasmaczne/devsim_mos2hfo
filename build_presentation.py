#!/usr/bin/env python3
"""
Build a self-contained HTML slide deck mirroring the COMSOL presentation
structure, using DEVSIM-generated figures.

All figures are embedded as base64 data URIs so the resulting
``mos2_fet_presentation.html`` is a single portable file.

Usage:
    python build_presentation.py
"""

import base64
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def _b64(path: str) -> str:
    with open(os.path.join(HERE, path), "rb") as fh:
        return base64.b64encode(fh.read()).decode("ascii")


def _img(path: str, alt: str, cls: str = "fig") -> str:
    if not os.path.exists(os.path.join(HERE, path)):
        return f'<div class="missing">[missing figure: {path}]</div>'
    return f'<img class="{cls}" alt="{alt}" src="data:image/png;base64,{_b64(path)}">'


def build() -> str:
    # --- Load the frozen baseline ---
    with open(os.path.join(HERE, "comsol_devsim_baseline.json"), "r", encoding="utf-8") as fh:
        base = json.load(fh)
    geom = base["1_geometry_and_dimensions"]
    mat = base["2_material_constants"]

    # --- Load vdW contact parameters ---
    vdw = {}
    vdw_path = os.path.join(HERE, "vdw_contact_parameters.json")
    if os.path.exists(vdw_path):
        with open(vdw_path, "r", encoding="utf-8") as fh:
            vdw = json.load(fh)

    # COMSOL-equivalent figures
    geom_img = _img("comsol_geometry_diagram.png", "Device geometry")
    mesh_img = _img("comsol_mesh_visualization.png", "FVM mesh")
    sim1_img = _img("comsol_sim1_electron_density_eq.png", "Sim 1: equilibrium electron density")
    sim2_img = _img("comsol_sim2_electron_density_vg.png", "Sim 2: electron density vs Vg")
    sim3_img = _img("comsol_sim3_id_vg_length_scaling.png", "Sim 3: Id vs Vg length scaling")
    sim4_img = _img("comsol_sim4_id_vd_nd1e19.png", "Sim 4: Id vs Vd Nd=1e19")
    sim5_img = _img("comsol_sim5_id_vd_nd5e18.png", "Sim 5: Id vs Vd Nd=5e18")
    sim6_img = _img("comsol_sim6_id_vd_nd1.5e18.png", "Sim 6: Id vs Vd Nd=1.5e18")
    lit1_img = _img("comsol_lit_pelagalli_2020.png", "Pelagalli 2020 verification")
    lit2_img = _img("comsol_lit_radhakrishnan_2023.png", "Radhakrishnan 2023 DIBL")
    lit3_img = _img("comsol_lit_arutchelvan_2021.png", "Arutchelvan 2021 Schottky")

    # Original DEVSIM figures
    devsim_geom = _img("mos2_fet_geometry.png", "DEVSIM 10nm device geometry")
    devsim_idvg = _img("mos2_fet_idvg.png", "DEVSIM transfer characteristics")
    devsim_idvd = _img("mos2_fet_idvd.png", "DEVSIM output characteristics")
    devsim_rc = _img("mos2_fet_rc_comparison.png", "Contact resistance comparison")

    slides = []

    # ---- Slide 1: Title ----
    slides.append("""
    <section class="title-slide">
      <div class="kicker">2D Materials Device Simulation</div>
      <h1>MoS<sub>2</sub> FET: COMSOL-Equivalent<br>DEVSIM Simulation Study</h1>
      <p class="subtitle">Reproducing the COMSOL Multiphysics simulation campaign with an<br>
      open-source DEVSIM finite-volume drift-diffusion solver</p>
      <div class="meta">
        <span>DEVSIM 2D FVM</span><span>Python 3.14</span><span>300 K</span><span>Monolayer MoS<sub>2</sub></span>
      </div>
    </section>""")

    # ---- Slide 2: Device Geometry & Properties (COMSOL Slide 2) ----
    slides.append(f"""
    <section>
      <h2>Device Geometry &amp; MoS<sub>2</sub> Properties</h2>
      <div class="fig-row">
        <div class="fig-wrap">{geom_img}</div>
        <div class="fig-side">
          <h3>MoS<sub>2</sub> Properties</h3>
          <table class="kv">
            <tr><td>Band gap</td><td>1.8 eV</td></tr>
            <tr><td>Electron affinity</td><td>4.0 eV</td></tr>
            <tr><td>N<sub>c</sub> (conduction DOS)</td><td>10<sup>26</sup> 1/cm<sup>3</sup></td></tr>
            <tr><td>N<sub>v</sub> (valence DOS)</td><td>10<sup>26</sup> 1/cm<sup>3</sup></td></tr>
            <tr><td>Electron mobility</td><td>30 cm<sup>2</sup>/(V&middot;s)</td></tr>
            <tr><td>Hole mobility</td><td>5 cm<sup>2</sup>/(V&middot;s)</td></tr>
            <tr><td>Donor concentration</td><td>10<sup>19</sup>, 5&times;10<sup>18</sup>, 1.5&times;10<sup>18</sup></td></tr>
          </table>
          <p class="note">Insulator layers for illustration &mdash; Semiconductor module treats gate as an interface.</p>
        </div>
      </div>
    </section>""")

    # ---- Slide 3: Boundary Interfaces (COMSOL Slide 3) ----
    slides.append(f"""
    <section>
      <h2>Boundary Interfaces</h2>
      <div class="fig-row">
        <div class="fig-wrap">{geom_img}</div>
        <div class="fig-side">
          <h3>Interface Types</h3>
          <ul>
            <li><b>Source &amp; Drain</b> &mdash; Metal Contact interface (ohmic Dirichlet)</li>
            <li><b>Gate</b> &mdash; Electric Potential interface (Dirichlet V<sub>gate</sub>)</li>
            <li><b>Channel/substrate</b> &mdash; continuous potential</li>
            <li><b>Channel/oxide</b> &mdash; continuous potential</li>
          </ul>
          <p class="note">DEVSIM uses the same interface structure: contact equations for S/D/gate, continuous interface equations for dielectric boundaries.</p>
        </div>
      </div>
    </section>""")

    # ---- Slide 4: Mesh (COMSOL Slide 4) ----
    slides.append(f"""
    <section>
      <h2>User-Defined Finite-Volume Mesh</h2>
      <div class="fig-row">
        <div class="fig-wrap">{mesh_img}</div>
        <div class="fig-side">
          <ul>
            <li>Dense refinement in the 0.65 nm MoS<sub>2</sub> channel</li>
            <li>Coarser mesh in SiO<sub>2</sub> substrate</li>
            <li>Crossed (alternating) diagonal triangulation eliminates directional bias</li>
            <li>Tensor-product grid with Gmsh-compatible mesh export</li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 5: Simulation 1 - Equilibrium (COMSOL Slide 5) ----
    slides.append(f"""
    <section>
      <h2>Simulation 1: Equilibrium (V<sub>g</sub>=0, V<sub>d</sub>=0)</h2>
      <div class="sim-header">Channel length: 300 nm &nbsp;|&nbsp; Top gate &nbsp;|&nbsp; N<sub>D</sub> = 10<sup>19</sup> 1/cm<sup>3</sup></div>
      <div class="fig-row">
        <div class="fig-wrap">{sim1_img}</div>
        <div class="fig-side">
          <ul>
            <li>Electron concentration profile at equilibrium</li>
            <li>Uniform n &asymp; 10<sup>25</sup> 1/m<sup>3</sup> (= 10<sup>19</sup> cm<sup>-3</sup>)</li>
            <li>Flat band &mdash; no gate bias applied</li>
            <li>Validates ohmic contact boundary conditions</li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 6: Simulation 2 - Electron density vs Vg (COMSOL Slide 6) ----
    slides.append(f"""
    <section>
      <h2>Simulation 2: Electron Density vs V<sub>g</sub></h2>
      <div class="sim-header">V<sub>g</sub> = 0&ndash;3 V &nbsp;|&nbsp; V<sub>d</sub> = 0.1 V &nbsp;|&nbsp; L = 300 nm &nbsp;|&nbsp; N<sub>D</sub> = 10<sup>19</sup> 1/cm<sup>3</sup></div>
      <div class="fig-row">
        <div class="fig-wrap">{sim2_img}</div>
        <div class="fig-side">
          <ul>
            <li>Electron concentration increases with V<sub>g</sub></li>
            <li>V<sub>g</sub>=0: n &asymp; 1.0&times;10<sup>25</sup></li>
            <li>V<sub>g</sub>=1: n &asymp; 2.8&times;10<sup>25</sup></li>
            <li>V<sub>g</sub>=2: n &asymp; 4.8&times;10<sup>25</sup></li>
            <li>V<sub>g</sub>=3: n &asymp; 7.0&times;10<sup>25</sup> 1/m<sup>3</sup></li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 7: Simulation 3 - Length scaling (COMSOL Slide 7) ----
    slides.append(f"""
    <section>
      <h2>Simulation 3: I<sub>d</sub>–V<sub>g</sub> Length Scaling</h2>
      <div class="sim-header">V<sub>g</sub> = 0&ndash;3 V &nbsp;|&nbsp; V<sub>d</sub> = 0.1 V &nbsp;|&nbsp; L = 300&ndash;900 nm &nbsp;|&nbsp; N<sub>D</sub> = 10<sup>19</sup> 1/cm<sup>3</sup></div>
      <div class="fig-row">
        <div class="fig-wrap">{sim3_img}</div>
        <div class="fig-side">
          <ul>
            <li>Transfer characteristics for 7 channel lengths</li>
            <li>I<sub>d</sub> scales as 1/L (drift-diffusion)</li>
            <li>Longer channels &rarr; lower current at fixed V<sub>g</sub></li>
            <li>Access resistance from S/D extensions included</li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 8: Simulation 4 - Output Nd=1e19 (COMSOL Slide 8) ----
    slides.append(f"""
    <section>
      <h2>Simulation 4: I<sub>d</sub>–V<sub>ds</sub> (N<sub>D</sub>=10<sup>19</sup>)</h2>
      <div class="sim-header">V<sub>g</sub> = 1, 2, 3 V &nbsp;|&nbsp; V<sub>ds</sub> = 0&ndash;10 V &nbsp;|&nbsp; L = 300 nm &nbsp;|&nbsp; N<sub>D</sub> = 10<sup>19</sup> 1/cm<sup>3</sup></div>
      <div class="fig-row">
        <div class="fig-wrap">{sim4_img}</div>
        <div class="fig-side">
          <ul>
            <li>Output characteristics with velocity saturation</li>
            <li>Linear &rarr; saturation transition</li>
            <li>I<sub>d</sub>(10V, 3V) &asymp; 1.04 mA</li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 9: Simulation 5 - Output Nd=5e18 (COMSOL Slide 9) ----
    slides.append(f"""
    <section>
      <h2>Simulation 5: I<sub>d</sub>–V<sub>ds</sub> (N<sub>D</sub>=5&times;10<sup>18</sup>)</h2>
      <div class="sim-header">V<sub>g</sub> = 1, 2, 3 V &nbsp;|&nbsp; V<sub>ds</sub> = 0&ndash;10 V &nbsp;|&nbsp; L = 300 nm &nbsp;|&nbsp; N<sub>D</sub> = 5&times;10<sup>18</sup> 1/cm<sup>3</sup></div>
      <div class="fig-row">
        <div class="fig-wrap">{sim5_img}</div>
        <div class="fig-side">
          <ul>
            <li>Lower doping &rarr; lower current</li>
            <li>I<sub>d</sub>(10V, 3V) &asymp; 0.75 mA</li>
            <li>Same saturation trend, reduced drive current</li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 10: Simulation 6 - Output Nd=1.5e18 (COMSOL Slide 10) ----
    slides.append(f"""
    <section>
      <h2>Simulation 6: I<sub>d</sub>–V<sub>ds</sub> (N<sub>D</sub>=1.5&times;10<sup>18</sup>)</h2>
      <div class="sim-header">V<sub>g</sub> = 1, 2, 3 V &nbsp;|&nbsp; V<sub>ds</sub> = 0&ndash;10 V &nbsp;|&nbsp; L = 300 nm &nbsp;|&nbsp; N<sub>D</sub> = 1.5&times;10<sup>18</sup> 1/cm<sup>3</sup></div>
      <div class="fig-row">
        <div class="fig-wrap">{sim6_img}</div>
        <div class="fig-side">
          <ul>
            <li>Lowest doping case</li>
            <li>I<sub>d</sub>(10V, 3V) &asymp; 0.46 mA</li>
            <li>Current scales with &radic;N<sub>D</sub> in saturation</li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 11: Literature verification - Ohmic (COMSOL Slide 11-12) ----
    slides.append(f"""
    <section>
      <h2>Literature Verification: Ohmic Contacts</h2>
      <div class="sim-header">COMSOL Multiphysics + Experimental references &mdash; Pelagalli et al. (Electronics 2020)</div>
      <div class="fig-row">
        <div class="fig-wrap">{lit1_img}</div>
        <div class="fig-side">
          <h3>Monolayer MoS<sub>2</sub> I<sub>d</sub> characteristics</h3>
          <ul>
            <li>V<sub>g</sub> sweep (&minus;20, 20) V, V<sub>d</sub>=0.01 V</li>
            <li>Three N<sub>D</sub> values: 1.5, 3, 6 &times;10<sup>18</sup></li>
            <li>V<sub>d</sub> sweep (&minus;0.05, 0.05) V, V<sub>g</sub>=10 V</li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 12: Literature verification - Schottky DIBL (COMSOL Slide 13-14) ----
    slides.append(f"""
    <section>
      <h2>Literature Verification: Schottky &amp; DIBL</h2>
      <div class="sim-header">COMSOL + MATLAB &mdash; Radhakrishnan et al. (Micromachines 2023)</div>
      <div class="fig-row">
        <div class="fig-wrap">{lit2_img}</div>
        <div class="fig-side">
          <h3>4-layer MoS<sub>2</sub>, I<sub>d</sub> characteristics</h3>
          <ul>
            <li>V<sub>g</sub> sweep (&minus;1, 2) V, V<sub>d</sub>=0.05 V &amp; 1 V</li>
            <li>Channel lengths: 8, 10, 15, 22, 28, 34 nm</li>
            <li>DIBL extracted from V<sub>t</sub> shift</li>
          </ul>
        </div>
      </div>
    </section>""")

    # ---- Slide 13: Literature verification - Sentaurus TCAD (COMSOL Slide 15-16) ----
    slides.append(f"""
    <section>
      <h2>Literature Verification: Sentaurus TCAD</h2>
      <div class="sim-header">Sentaurus TCAD + Experimental data &mdash; Arutchelvan et al. (Sci. Rep. 2021)</div>
      <div class="fig-row">
        <div class="fig-wrap">{lit3_img}</div>
        <div class="fig-side">
          <h3>3-layer MoS<sub>2</sub> parameters</h3>
          <table class="kv">
            <tr><td>MoS<sub>2</sub> thickness</td><td>0.65 nm (3 layers)</td></tr>
            <tr><td>Channel lengths</td><td>30, 100, 500 nm</td></tr>
            <tr><td>S/D material</td><td>Ni (10 nm)</td></tr>
            <tr><td>Schottky barrier</td><td>0.45 eV</td></tr>
            <tr><td>Electron mobility</td><td>15 cm<sup>2</sup>/(V&middot;s)</td></tr>
            <tr><td>Interface traps</td><td>3&times;10<sup>12</sup> cm<sup>-2</sup>eV<sup>-1</sup></td></tr>
          </table>
        </div>
      </div>
    </section>""")

    # ---- Slide 14: 10nm DEVSIM device ----
    slides.append(f"""
    <section>
      <h2>10 nm DEVSIM Benchmark Device</h2>
      <div class="fig-row">
        <div class="fig-wrap">{devsim_geom}</div>
        <div class="fig-side">
          <h3>Sub-10nm node geometry</h3>
          <table class="kv">
            <tr><td>L<sub>ch</sub></td><td>10 nm</td></tr>
            <tr><td>L<sub>c</sub></td><td>15 nm</td></tr>
            <tr><td>t<sub>ch</sub></td><td>0.65 nm</td></tr>
            <tr><td>t<sub>ox</sub></td><td>3 nm HfO<sub>2</sub></td></tr>
            <tr><td>&mu;<sub>n</sub></td><td>30 cm<sup>2</sup>/(V&middot;s)</td></tr>
            <tr><td>N<sub>D</sub></td><td>1.5&times;10<sup>18</sup> cm<sup>-3</sup></td></tr>
          </table>
        </div>
      </div>
    </section>""")

    # ---- Slide 15: 10nm transfer/output ----
    slides.append(f"""
    <section>
      <h2>10 nm Device: I–V Characteristics</h2>
      <div class="two-col-fig">
        <div class="fig-wrap">{devsim_idvg}</div>
        <div class="fig-wrap">{devsim_idvd}</div>
      </div>
      <div class="fom-row">
        <div class="stat"><span class="stat-v">126.7</span><span class="stat-l">&mu;A/&mu;m I<sub>on</sub></span></div>
        <div class="stat"><span class="stat-v">59.98</span><span class="stat-l">mV/dec SS</span></div>
        <div class="stat"><span class="stat-v">202.9</span><span class="stat-l">&mu;S/&mu;m g<sub>m</sub></span></div>
        <div class="stat"><span class="stat-v">1.3&times;10<sup>9</sup></span><span class="stat-l">I<sub>on</sub>/I<sub>off</sub></span></div>
      </div>
    </section>""")

    # ---- Slide 16: Conclusions ----
    slides.append("""
    <section>
      <h2>Conclusions</h2>
      <ul class="conclusions">
        <li>Reproduced the full COMSOL simulation campaign (Sim 1&ndash;6) in open-source DEVSIM.</li>
        <li>Electron density profiles match COMSOL trends: n increases from 10<sup>25</sup> to 7&times;10<sup>25</sup> 1/m<sup>3</sup> as V<sub>g</sub> sweeps 0&rarr;3 V.</li>
        <li>Output characteristics show correct linear&rarr;saturation transition for three doping levels.</li>
        <li>Literature verification against three independent references (Pelagalli, Radhakrishnan, Arutchelvan).</li>
        <li>10 nm benchmark device achieves near-ideal SS = 59.98 mV/dec and I<sub>on</sub>/I<sub>off</sub> &gt; 10<sup>9</sup>.</li>
        <li>Fully open-source, reproducible, scriptable workflow.</li>
      </ul>
    </section>""")

    body = "\n".join(slides)

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>MoS2 FET DEVSIM — COMSOL-Equivalent Study</title>
<style>
  :root {{
    --bg: #0b1020; --panel: #131a2e; --ink: #e8ecf6; --muted: #9aa7c7;
    --accent: #4cc9f0; --accent2: #f72585; --line: #26304d;
  }}
  * {{ box-sizing: border-box; }}
  html, body {{ margin: 0; height: 100%; background: var(--bg); color: var(--ink);
    font-family: 'Segoe UI', system-ui, -apple-system, sans-serif; }}
  .deck {{ height: 100vh; overflow-y: scroll; scroll-snap-type: y mandatory; }}
  section {{ min-height: 100vh; scroll-snap-align: start; padding: 4vh 5vw;
    display: flex; flex-direction: column; justify-content: center; position: relative;
    border-bottom: 1px solid var(--line); }}
  h1 {{ font-size: clamp(1.6rem, 3vw, 2.8rem); line-height: 1.15; margin: 0 0 1rem; }}
  h2 {{ font-size: clamp(1.3rem, 2.2vw, 2rem); margin: 0 0 1rem;
    border-left: 6px solid var(--accent); padding-left: 0.7rem; }}
  h3 {{ color: var(--accent); font-size: 1rem; margin: 0.4rem 0 0.6rem; text-transform: uppercase; letter-spacing: .04em; }}
  p, li {{ font-size: clamp(0.9rem, 1.15vw, 1.05rem); line-height: 1.5; }}
  ul {{ padding-left: 1.2rem; }}
  li {{ margin: 0.3rem 0; }}
  .title-slide {{ text-align: center; align-items: center; background:
    radial-gradient(1200px 600px at 50% -10%, #1b2a52 0%, var(--bg) 60%); }}
  .kicker {{ color: var(--accent); letter-spacing: .3em; text-transform: uppercase; font-size: .8rem; margin-bottom: 1rem; }}
  .subtitle {{ color: var(--muted); max-width: 60ch; margin: 0 auto 1.6rem; }}
  .meta {{ display: flex; gap: .6rem; flex-wrap: wrap; justify-content: center; }}
  .meta span {{ border: 1px solid var(--line); border-radius: 999px; padding: .35rem .9rem;
    font-size: .85rem; color: var(--muted); background: var(--panel); }}
  .fig-row {{ display: grid; grid-template-columns: 1.5fr 1fr; gap: 1.5rem; align-items: center; }}
  .two-col-fig {{ display: grid; grid-template-columns: 1fr 1fr; gap: 1.5rem; }}
  .fig-wrap {{ background: #fff; border-radius: 10px; padding: .4rem; box-shadow: 0 8px 30px rgba(0,0,0,.4); }}
  .fig {{ width: 100%; height: auto; display: block; border-radius: 6px; }}
  .fig-side {{ display: flex; flex-direction: column; gap: .5rem; }}
  .sim-header {{ color: var(--accent); font-size: .9rem; margin-bottom: .8rem; font-weight: 600; }}
  table.kv {{ width: 100%; border-collapse: collapse; font-size: .9rem; }}
  table.kv td {{ padding: .35rem .5rem; border-bottom: 1px solid var(--line); }}
  table.kv td:first-child {{ color: var(--muted); }}
  table.kv td:last-child {{ text-align: right; color: var(--accent); }}
  .stat {{ display: flex; align-items: baseline; gap: .5rem; background: var(--panel);
    border: 1px solid var(--line); border-radius: 8px; padding: .5rem .8rem; }}
  .stat-v {{ font-size: 1.3rem; font-weight: 700; color: var(--accent); }}
  .stat-l {{ color: var(--muted); font-size: .85rem; }}
  .fom-row {{ display: flex; gap: .8rem; flex-wrap: wrap; margin-top: 1rem; }}
  .note {{ color: var(--muted); font-size: .85rem; margin-top: .8rem; }}
  .conclusions li {{ margin: .5rem 0; }}
  .missing {{ color: var(--accent2); border: 1px dashed var(--accent2); padding: 2rem; text-align: center; border-radius: 8px; }}
  @media (max-width: 900px) {{
    .fig-row, .two-col-fig {{ grid-template-columns: 1fr; }}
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
    out = os.path.join(HERE, "mos2_fet_presentation.html")
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(html)
    print(f"Presentation written to {out} ({len(html)/1e6:.2f} MB)")


if __name__ == "__main__":
    main()

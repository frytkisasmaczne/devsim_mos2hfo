# MoS₂ FET DEVSIM Model: Detailed Explanation

This document explains the model, its present validation status, and the protocol required for a defensible COMSOL-versus-DEVSIM comparison.

## Quick start

```bash
# 1. Clone the repository
git clone git@github.com:frytkisasmaczne/devsim_mos2hfo.git
cd devsim_mos2hfo

# 2. Create a virtual environment (Python 3.13+ required)
python3.13 -m venv .venv
source .venv/bin/activate

# 3. Install the package and all dependencies (editable mode)
pip install -e .

# 4. Run the baseline validation suite
mos2-fet
```

> **Windows note:** DEVSIM requires a BLAS/LAPACK math library at runtime. On Windows, `scipy_openblas32` is installed automatically as a dependency and provides the needed DLLs. If you see `MISSING DLL` errors, ensure the package is installed (`pip install scipy_openblas32`) or set `DEVSIM_MATH_LIBS` to point to an alternative BLAS/LAPACK build (e.g. Intel MKL).

## Project layout

```
.
├── pyproject.toml                   # Package metadata, dependencies, entry points
├── requirements.txt                 # Pinned dependencies (alternative to pip install -e .)
├── src/mos2_fet/                    # Python package
│   ├── __init__.py
│   ├── mos2_fet_devsim.py            # Main DEVSIM simulation engine + CLI
│   ├── simulate_vdw_contacts.py      # ASE atomistic vdW contact resistance simulation
│   ├── generate_comsol_equivalent_figures.py  # COMSOL-equivalent figure generation suite
│   └── build_presentation.py         # Self-contained HTML slide deck builder
├── tests/                           # Standalone DEVSIM test scripts
│   ├── test_sim2.py
│   └── test_comsol_mesh.py
├── assets/                          # Reference data (committed)
│   ├── comsol_devsim_baseline.json   # Frozen COMSOL-vs-DEVSIM baseline
│   ├── vdw_contact_parameters.json  # ASE-computed vdW contact parameters
│   └── *.drawio                     # Solver flow diagrams
└── output/                          # Generated files (gitignored)
    ├── *.png                        # Simulation figures
    ├── *.svg                        # Vector graphics
    ├── *.vtu / *.vtm / *.visit      # VTK mesh exports
    └── *.html                       # Presentation deck
```

## How to run

After `pip install -e .`, four console commands are available:

| Command | Script |
|---|---|
| `mos2-fet` | Main DEVSIM simulation engine |
| `mos2-fet-vdw` | ASE vdW contact resistance simulation |
| `mos2-fet-figures` | COMSOL-equivalent figure generation |
| `mos2-fet-presentation` | HTML slide deck builder |

You can also run any script directly with `python -m mos2_fet.<module>`.

```bash
# Run the baseline validation suite and export output/comsol_devsim_baseline.json
mos2-fet

# Run coupled I_D-V_GS transfer and I_D-V_DS output curves (ideal contacts, Rc = 0)
mos2-fet --iv

# Compare ideal contacts (Rc=0), post-processed Rc, and self-consistent circuit Rc (124 Ohm*um)
mos2-fet --compare-rc --rc 124.0

# Benchmark 2D DEVSIM FVM against the 1D Pao-Sah / contact-screened analytical compact model
mos2-fet --compare-compact

# Compare frozen DEVSIM baseline against a COMSOL JSON/CSV export
mos2-fet --compare-comsol comsol_reference.json

# Run coupled I-V sweeps with 2D Fermi-Dirac quantum capacitance, vertical/lateral mobility degradation, and Schottky/thermionic contacts
mos2-fet --iv --fermi2d --theta-mob 0.25 --vsat 4.0e6 --self-consistent-rc --rc 124.0 --schottky-barrier 0.02 --contact-velocity 1.0e7

# Run atomistic ASE van der Waals gap simulation across contact metals and export JSON parameters
mos2-fet-vdw --metal Bi --print-all-metals

# Run DEVSIM sweeps directly ingesting the ASE-computed vdW contact parameters
mos2-fet --iv --vdw-contact-file assets/vdw_contact_parameters.json

# Export device to VTK intermediate (.vtm/.vtu) and render geometry to human-readable PNG and vector SVG
mos2-fet --plot-geometry

# Generate all COMSOL-equivalent figures
mos2-fet-figures

# Build the self-contained HTML slide deck (embeds all DEVSIM figures as base64)
mos2-fet-presentation
```

All generated outputs (figures, VTK files, presentation HTML) are written to `output/`.

Running `mos2-fet` executes the complete fallback-free validation sequence:

- zero-bias equilibrium,
- equilibrium gate continuation ($V_G = 0 \to 0.1\ \mathrm{V}$),
- coupled $V_{DS} = 1\ \mathrm{mV}$ drift-diffusion transport with scaling/continuity audits,
- a low-bias $V_G$ sweep ($-0.1\ \mathrm{V} \to +0.2\ \mathrm{V}$),
- high-bias $V_{DS}$ continuation ($1\ \mathrm{mV} \to 0.5\ \mathrm{V}$) recording every accepted step,
- a coarse/medium/fine mesh-convergence study,
- export of the frozen COMSOL-versus-DEVSIM baseline comparison package to `output/comsol_devsim_baseline.json`.

## 1. What this program is

The file `mos2_fet_devsim.py` is a DEVSIM finite-volume 2D device simulation model of a short-channel MoS₂ FET with:

- a 10 nm channel and 15 nm source/drain extensions,
- MoS₂ as the 2D semiconductor channel,
- HfO₂ as the high-k top gate dielectric,
- SiO₂ as the buried substrate dielectric,
- source/drain ohmic contacts (supporting ideal contacts, post-processed $R_c$, and self-consistent circuit-coupled $R_c$),
- coupled 2D Poisson and Scharfetter-Gummel electron drift-diffusion transport,
- optional Caughey–Thomas ($\beta = 2$) lateral velocity saturation and 2D Fermi-Dirac quantum capacitance.

It has three major phases:

1. `build_mesh()` creates geometry, interfaces, and contacts.
2. `setup_physics()` creates node models, edge models, equations, boundary conditions, and optional DEVSIM circuit nodes for self-consistent contact resistance.
3. `solve_equilibrium()`, validation audits, `run_sweep()`, and `run_output_sweep()` execute the baseline validation suite (`output/comsol_devsim_baseline.json`) and full coupled $I_D$–$V_{GS}$ / $I_D$–$V_{DS}$ sweeps.

---

## 2. Geometry and units

The script uses centimeters internally because semiconductor device equations normally use:

- distance: cm,
- charge density: C/cm³,
- electric field: V/cm,
- permittivity: F/cm,
- mobility: cm²/(V·s),
- current density: A/cm² or A/cm depending on the 2D convention.

The conversion is:

```python
nm = 1.0e-7
```

because 1 nm = 10⁻⁷ cm.

The main dimensions are:

- channel length: 10 nm,
- contact extension on each side: 15 nm,
- MoS₂ thickness: 0.7 nm,
- oxide thickness: 3 nm,
- buried oxide/substrate thickness: 10 nm.

The mesh is a tensor-like rectangular mesh refined near the channel and contacts, surrounded by a $1\ \mathrm{nm}$ `ambient` margin so internal boundary contacts capture every boundary node. The regions are:

- `substrate`: SiO₂ buried oxide, from $y = -t_{\mathrm{box}}$ to $y = 0$,
- `channel`: MoS₂, from $y = 0$ to $y = t_{\mathrm{ch}}$,
- `gate_oxide`: HfO₂, from $y = t_{\mathrm{ch}}$ to $y = t_{\mathrm{ch}} + t_{\mathrm{ox}}$,
- `gate_electrode`: an equipotential metal region above `gate_oxide`,
- `ambient`: surrounding padding region required by DEVSIM's 2D tensor mesh contact rules.

The `source` and `drain` contacts span the full vertical channel boundaries at $x = -L_c$ and $x = L_{\mathrm{ch}} + L_c$, and the planar `gate` contact is attached directly to the horizontal `gate_oxide` / `gate_electrode` boundary at $y = t_{\mathrm{ch}} + t_{\mathrm{ox}}$.

### Contact geometry note

In DEVSIM 2D tensor meshes, `add_2d_contact` only recognizes nodes on an internal boundary between two mesh regions, omitting nodes on the outermost mesh perimeter. Adding the surrounding `ambient` padding and placing `gate_electrode` above `gate_oxide` allows a planar equipotential top gate at $y = t_{\mathrm{ch}} + t_{\mathrm{ox}}$ and full vertical `source`/`drain` contacts—matching standard COMSOL terminal boundaries directly.

---

## 3. Physical equations

### 3.1 Poisson equation

The electrostatic equation is:

$$
\nabla \cdot (\varepsilon \nabla \phi) = -\rho
$$

where:

- $\phi$ is electrostatic potential,
- $\varepsilon = \varepsilon_r \varepsilon_0$,
- $\rho$ is charge density.

In the channel, the script uses donor and electron sheet charge converted over the numerical channel thickness:

$$
\rho = \frac{q(N_{D,s}-n_s)}{t_{\mathrm{ch}}}
$$

where:

- $q$ is the elementary charge,
- $N_{D,s}$ is donor sheet density,
- $n_s = N_{D,s} f_n$ is electron sheet density (with dimensionless carrier fraction $f_n$),
- $t_{\mathrm{ch}}$ is the numerical MoS₂ thickness.

In the dielectric regions there are no mobile carriers, so the equation reduces to Laplace's equation:

$$
\nabla \cdot (\varepsilon \nabla \phi) = 0
$$

The edge electric field is represented as:

$$
E_{\mathrm{edge}} = (\phi_{n0}-\phi_{n1})L^{-1}
$$

and the dielectric displacement flux is:

$$
D = \varepsilon E
$$

---

### 3.2 Sheet charge and resolved gate

The model represents the monolayer sheet density $n_s$ as an equivalent volumetric density inside the numerical thickness $t_{\mathrm{ch}}$:

$$
\rho_{\mathrm{ch}}
= \frac{q(N_{D,s}-n_s)}{t_{\mathrm{ch}}}
$$

where $N_{D,s}$ and $n_s$ are in $\mathrm{cm^{-2}}$. This preserves the total charge per unit area across the $0.7\ \mathrm{nm}$ monolayer thickness.

The mesh contains:

- a SiO₂ buried-oxide `substrate` region,
- a MoS₂ `channel` region,
- an HfO₂ `gate_oxide` region,
- an equipotential `gate_electrode` region above the oxide,
- `channel_substrate` and `channel_oxide` continuous-potential interfaces,
- a planar `gate` terminal on the top surface of `gate_oxide` ($y = t_{\mathrm{ch}} + t_{\mathrm{ox}}$).

Because DEVSIM assembles `node_model + div(Permittivity * ElectricField) = 0`, i.e. $\nabla \cdot (\varepsilon \nabla \phi) = +\text{node\_model}$, the channel `SpaceCharge` node model supplies $-\rho$:

$$
\text{SpaceCharge} = -\rho_{\mathrm{ch}} = -\frac{q N_{D,s}(1 - f_n)}{t_{\mathrm{ch}}}
$$

with Newton derivative:

$$
\frac{\partial\,\text{SpaceCharge}}{\partial f_n} = +\frac{q N_{D,s}}{t_{\mathrm{ch}}}
$$

For equilibrium, the code uses the Boltzmann 2D carrier-statistics relation (or exact 2D Fermi-Dirac statistics when `--fermi2d` is enabled) consistent with zero Scharfetter–Gummel flux:

$$
n_s = N_{D,s}\exp\left(+\frac{\phi}{V_T}\right)
$$

so positive gate bias ($\phi > 0$) accumulates electrons in the n-type MoS₂ channel while maintaining $J_n = 0$ at $V_{DS} = 0$. In 2D DEVSIM, edge fluxes are integrated over dual control-volume faces (`EdgeCouple`, in cm), so `ElectronCurrent` uses the volumetric density $N_{D,s}/t_{\mathrm{ch}}$ ($\mathrm{cm^{-3}}$) to yield linear terminal current density in $\mathrm{A/cm}$.

---

## 4. Drift-diffusion transport

The electron current density in continuous form is:

$$
J_n = q\mu_n n E + q\mu_n V_T \nabla n
$$

where:

- $\mu_n$ is electron mobility,
- $n$ is electron density,
- $E$ is electric field,
- $V_T = kT/q$ is thermal voltage ($\approx 0.02585\ \mathrm{V}$ at $300\ \mathrm{K}$).

The steady-state current continuity equation is:

$$
\nabla \cdot J_n = 0
$$

The code discretizes this with the Scharfetter–Gummel method, which remains stable when the potential changes by multiple thermal voltages between neighboring nodes. For an edge potential difference:

$$
v = \frac{\phi_{n0}-\phi_{n1}}{V_T}
$$

the Bernoulli function is:

$$
B(v)=\frac{v}{e^v-1}, \qquad B(0)=1, \qquad B(-v)=B(v)+v
$$

DEVSIM exposes $B(v)$ and its derivative as `B(v_diff)` and `dBdx(v_diff)`, from which the model constructs `Bern01 = B(v_diff)` and `Bern10 = Bern01 + v_diff`.

For the DEVSIM edge orientation from node $n_0$ to node $n_1$, the volumetric electron edge current density (in $\mathrm{A/cm^2}$) is:

$$
J_{n,01} =
q\mu_n V_T L^{-1}\frac{N_{D,s}}{t_{\mathrm{ch}}}
\left[f_{n,1}B(-v)-f_{n,0}B(v)\right]
$$

where $f_n = n_s/N_{D,s}$ is the normalized carrier fraction. Analytical derivatives of $J_{n,01}$ with respect to `ElectronFraction` and `Potential` at both edge endpoints ($n_0, n_1$) are supplied explicitly for quadratic Newton convergence.

---

## 5. Contacts and boundary conditions

At source and drain, the code imposes:

$$
\phi = V_{\mathrm{contact}}
$$

and:

$$
n_s = N_{D,s} \quad (f_n = 1)
$$

For the ideal-contact baseline ($R_c = 0$), $V_{\mathrm{source}} = 0\ \mathrm{V}$ and $V_{\mathrm{drain}} = V_{DS}$. When `--self-consistent-rc` is enabled with $R_c > 0$, DEVSIM couples the source and drain contacts to internal circuit nodes $V_{\mathrm{source,int}}$ and $V_{\mathrm{drain,int}}$ connected through series resistors $R_S = R_D = R_c\ [\Omega\cdot\mu\mathrm{m}] \times 10^{-4}\ [\Omega\cdot\mathrm{cm}]$ to external voltage sources $V_{\mathrm{src}} = 0\ \mathrm{V}$ and $V_{\mathrm{drn}} = V_{DS,\mathrm{ext}}$, solving:

$$
V_{\mathrm{source,int}} = I_D R_c, \qquad V_{\mathrm{drain,int}} = V_{DS,\mathrm{ext}} - I_D R_c
$$

self-consistently inside the full Newton Jacobian.

The planar top gate electrode at $y = t_{\mathrm{ch}} + t_{\mathrm{ox}}$ imposes:

$$
\phi = V_G - \Delta\Phi
$$

across the entire horizontal `gate_oxide` / `gate_electrode` interface, matching standard 2D COMSOL terminal geometry directly.

---

## 6. Numerical conditioning and adaptive continuation

Coupled 2D Poisson + Scharfetter–Gummel drift-diffusion across a $0.7\ \mathrm{nm}$ channel with $V_{DS} = 0.5\ \mathrm{V}$ ($\sim 19\,V_T$) is strongly nonlinear: potential variations enter the Bernoulli factors exponentially while carrier density enters the Poisson space charge directly. To keep the Newton system well-conditioned:

- the channel unknown is solved as the dimensionless normalized carrier fraction $f_n = n_s / N_{D,s}$ initialized at thermal equilibrium ($f_n = 1$);
- 2D Fermi-Dirac quantum capacitance (`--fermi2d`) uses the cancellation-free Bernoulli identity $\frac{e^r - 1}{r} = \frac{1}{B(r)}$ so subthreshold densities down to $f_n \sim 10^{-14}$ never suffer floating-point underflow;
- both the $V_{DS}$ (`_ramp_drain_to`) and $V_{GS}$ (`_ramp_gate_to`) loops use adaptive continuation with state rollback:
  1. Starts from the last converged solution state.
  2. Attempts a drain or gate voltage increment.
  3. Solves the coupled nonlinear Newton system.
  4. On convergence, snapshots the potential, carrier-fraction, and circuit-node state, records the accepted step, and increases the step size moderately (up to `max_step`).
  5. On failure, restores the previous converged snapshot, halves the step, and retries.
  6. Raises a hard error if the step falls below the minimum threshold.

---

## 7. Current validation status

The default validation suite (`mos2-fet`, $R_c = 0$) verifies that:

- the mesh is created with `channel`, `gate_oxide`, `substrate`, `gate_electrode`, and `ambient` regions;
- full-boundary `source`, `drain`, and planar top `gate` contacts are recognized;
- zero-bias equilibrium ($V_{DS}=0$, $V_G=0$) converges with $\phi = 0$, $n_s = 7\times 10^{10}\ \mathrm{cm^{-2}}$, and $\max |J_n| = 0$;
- a 17-point equilibrium gate continuation from $0$ to $0.1\ \mathrm{V}$ converges, accumulating channel sheet density from $7.0\times 10^{10}$ to $1.26\times 10^{12}\ \mathrm{cm^{-2}}$ ($\phi_{\max} \approx 0.0747\ \mathrm{V}$) while maintaining zero-bias SG flux consistency;
- **fully coupled** Newton drift-diffusion converges at $V_G = 0\ \mathrm{V}$, $V_{DS} = 1\ \mathrm{mV}$ with $I_{\mathrm{sim}} = 9.651\times 10^{-3}\ \mu\mathrm{A}/\mu\mathrm{m}$ versus the uniform-sheet drift estimate $I_{\mathrm{expected}} = 9.813\times 10^{-3}\ \mu\mathrm{A}/\mu\mathrm{m}$ ($\text{ratio} = 0.9835$) and source/drain continuity error $6.9\times 10^{-15}$;
- a coupled low-bias gate sweep ($V_G = -0.10\ \mathrm{V} \to +0.20\ \mathrm{V}$ at $V_{DS} = 1\ \mathrm{mV}$) converges smoothly from depletion ($I_D = 2.49\times 10^{-4}\ \mu\mathrm{A}/\mu\mathrm{m}$, $\mathrm{SS} \approx 61.3\ \mathrm{mV/dec}$ near $-0.1\ \mathrm{V}$) to accumulation ($I_D = 0.222\ \mu\mathrm{A}/\mu\mathrm{m}$);
- a 16-step high-bias drain continuation ($V_{DS} = 1\ \mathrm{mV} \to 0.50\ \mathrm{V}$ at $V_G = 0\ \mathrm{V}$) converges with $I_D = 0.3043\ \mu\mathrm{A}/\mu\mathrm{m}$ and source/drain continuity error $4.3\times 10^{-16}$, recording every accepted step;
- coarse ($555$ solved nodes), medium ($2233$ solved nodes), and fine ($8003$ solved nodes) meshes converge with medium-to-fine relative differences of $\Delta I_D / I_D = 0.0153\%$ and $\Delta \phi_{\max} / \phi_{\max} = 0.0609\%$;
- the frozen COMSOL-versus-DEVSIM baseline comparison package (including geometry, material constants, solver tolerances, accepted continuation steps, and 1D channel spatial profiles) is exported to `output/comsol_devsim_baseline.json`.

In addition, the coupled I–V and contact-resistance workflows (`--iv` and `--compare-rc`) verify that:

- at $V_{DS} = 0.50\ \mathrm{V}$, the full gate transfer sweep ($V_{GS} = -0.40\ \mathrm{V} \to +1.00\ \mathrm{V}$) and output curves ($V_{GS} \in \{-0.10, 0.00, +0.20, +0.50\}\ \mathrm{V}$) converge with $I_{\mathrm{on}} = 103.8\ \mu\mathrm{A}/\mu\mathrm{m}$, $I_{\mathrm{off}} = 7.37\times 10^{-8}\ \mu\mathrm{A}/\mu\mathrm{m}$, $I_{\mathrm{on}}/I_{\mathrm{off}} = 1.41\times 10^9$, $\mathrm{SS} = 60.0\ \mathrm{mV/dec}$, and peak $g_m = 174.3\ \mu\mathrm{S}/\mu\mathrm{m}$ (`output/mos2_fet_idvg.png`, `output/mos2_fet_idvd.png`);
- coupling $R_c = 124\ \Omega\cdot\mu\mathrm{m}$ self-consistently into the source/drain boundary conditions via DEVSIM circuit nodes (`--compare-rc --rc 124.0`, `output/mos2_fet_rc_comparison.png`) reduces $I_{\mathrm{on}}$ at $V_{GS,\mathrm{ext}} = 1.0\ \mathrm{V}$, $V_{DS,\mathrm{ext}} = 0.50\ \mathrm{V}$ from $103.8\ \mu\mathrm{A}/\mu\mathrm{m}$ to $99.87\ \mu\mathrm{A}/\mu\mathrm{m}$ (with internal $V_{DS,\mathrm{int}} = 0.4752\ \mathrm{V}$) and peak $g_m$ from $174.3$ to $170.5\ \mu\mathrm{S}/\mu\mathrm{m}$;
- enabling Caughey–Thomas ($\beta = 2$) lateral velocity saturation (`--vsat 4.0e6`) and self-consistent $R_c = 124\ \Omega\cdot\mu\mathrm{m}$ captures short-channel current saturation ($I_{\mathrm{on}} = 4.48\ \mu\mathrm{A}/\mu\mathrm{m}$, peak $g_m = 28.1\ \mu\mathrm{S}/\mu\mathrm{m}$);
- benchmarking the 2D DEVSIM finite-volume solution against the 1D Pao–Sah / contact-screened analytical compact model (`--compare-compact`, `output/mos2_fet_compact_comparison.png`) agrees within $0.134\%$ at $V_G = 0\ \mathrm{V}, V_{DS} = 1\ \mathrm{mV}$ and tracks the full 2D transfer curve across 10 orders of magnitude in $I_D$ at $V_{DS} = 0.50\ \mathrm{V}$;
- the automated COMSOL-versus-DEVSIM comparison pipeline (`--compare-comsol`, `output/mos2_fet_comsol_vs_devsim.png`) ingests JSON/CSV reference profiles and verifies $L_2$ profile agreement against the imported COMSOL reference.

---

## 8. Comparison with ordinary silicon MOSFETs

Typical silicon MOSFETs have mature and well-conditioned modeling workflows:

- silicon thickness and doping profiles are well-defined in 3D/2D volume;
- gate oxide interfaces and metal/semiconductor boundaries are explicitly meshed;
- carrier statistics, mobility degradation, velocity saturation, recombination, and quantum corrections are standard;
- commercial device simulators use continuation, damping, scaling, and mesh adaptation.

For a conventional long-channel MOSFET, the square-law approximation in saturation is:

$$
I_D=\frac{1}{2}\mu C_{\mathrm{ox}}\frac{W}{L}(V_{GS}-V_T)^2
$$

Modern short-channel devices depart from this because of velocity saturation, drain-induced barrier lowering (DIBL), mobility degradation, series contact resistance, channel-length modulation, and quantum confinement.

---

## 9. Physics of Monolayer MoS₂ FETs

MoS₂ FETs differ substantially from bulk silicon MOSFETs:

### 9.1 Atomically thin body

MoS₂ is approximately 0.6–0.7 nm thick for a monolayer. This gives strong electrostatic control but makes a sheet-density formulation natural:

$$
n_s\ [\mathrm{cm}^{-2}]
$$

mapped over the monolayer thickness $t_{\mathrm{ch}}$ rather than a bulk 3D doping profile.

### 9.2 Strong contact resistance and van der Waals gap

MoS₂ devices exhibit significant source/drain contact resistance due to Schottky barriers, Fermi-level pinning, van der Waals tunneling gaps, and contact current crowding. The configured $124\ \Omega\cdot\mu\mathrm{m}$ represents a low-resistance semimetal contact benchmark (e.g., $\mathrm{Bi}$ or $\mathrm{Y\text{-}InSe}$). The code supports:
- standalone atomistic simulation of the contact interface via ASE in `simulate_vdw_contacts.py`, which determines the equilibrium vdW gap $d_{\mathrm{vdW}}$, WKB quantum tunneling transmission $T_{\mathrm{vdW}}$, specific contact resistivity $\rho_c$, and transmission-line model (TLM) contact resistance $R_c$,
- export of vdW contact parameters to `output/vdw_contact_parameters.json`,
- ingestion into DEVSIM via `--vdw-contact-file <path>`,
- both post-processing voltage shifts and full self-consistent boundary coupling (`--self-consistent-rc` / `--compare-rc`) via DEVSIM circuit nodes (`V_source_int`, `V_drain_int`) and series resistors (`Rsrc`, `Rdrn`), as well as optional Schottky barrier offsets (`--schottky-barrier`) and finite thermionic injection velocity (`--contact-velocity`).

### 9.3 Lower low-field mobility than bulk silicon

The configured low-field mobility is $6\ \mathrm{cm^2/(V\cdot s)}$, within the typical experimental range for monolayer MoS₂ on high-$\kappa$ dielectrics.

### 9.4 High-k dielectric benefit

HfO₂ with $\kappa\approx20$ gives stronger gate capacitance than SiO₂ of the same thickness:

$$
C_{\mathrm{ox}}=\frac{\kappa\varepsilon_0}{t_{\mathrm{ox}}}
$$

This improves gate control and transconductance, though real MoS₂/HfO₂ interfaces also introduce interface traps ($D_{\mathrm{it}}$) and remote phonon scattering not modeled here.

### 9.5 Short-channel effects

At a 10 nm channel length, important physical effects include:

- drain-induced barrier lowering (DIBL),
- source-to-drain direct tunneling,
- lateral velocity saturation and vertical-field mobility degradation,
- contact-dominated resistance,
- 2D quantum capacitance ($C_q$).

While `--vsat`, `--theta-mob`, `--fermi2d`, `--schottky-barrier`, and `--contact-velocity` model lateral velocity saturation, vertical-field mobility degradation, 2D parabolic-band quantum capacitance (in both equilibrium and non-equilibrium Scharfetter–Gummel transport), and Schottky/thermionic contact injection, the drift-diffusion framework does not capture source-to-drain direct quantum tunneling or ballistic NEGF transport.

---

## 10. Architecture and physics extensions

Summary of the model architecture in `mos2_fet_devsim.py`:

1. Non-overlapping 2D regions (`substrate`, `channel`, `gate_oxide`, `gate_electrode`, `ambient`).
2. Planar top gate boundary at $y = t_{\mathrm{ch}} + t_{\mathrm{ox}}$ and full vertical `source`/`drain` boundaries.
3. Monolayer sheet carrier density $n_s\ [\mathrm{cm^{-2}}]$ mapped consistently over $t_{\mathrm{ch}}$ for both space charge and 2D `EdgeCouple` current integration.
4. Cancellation-free 2D parabolic-band Fermi-Dirac quantum capacitance (`--fermi2d`) in both equilibrium and non-equilibrium Scharfetter–Gummel transport using the Bernoulli identity $\frac{e^r - 1}{r} = \frac{1}{B(r)}$ with $r = \frac{N_{\mathrm{sheet}} f_n}{N_{2D}}$:
$$
\psi_{\mathrm{eff}} = \phi + V_T \ln\left(\frac{B(\alpha_0 f_n)}{B(\alpha_0)}\right)
$$
5. Self-consistent series contact resistance $R_c$ coupled into source and drain boundary conditions via DEVSIM circuit nodes (`--self-consistent-rc`, `--compare-rc`), plus optional Schottky barrier offset (`--schottky-barrier`) and finite thermionic contact injection velocity (`--contact-velocity`).
6. Optional vertical gate-field mobility degradation (`--theta-mob`) and smooth Caughey–Thomas ($\beta = 2$) lateral velocity saturation (`--vsat`) with analytical edge Jacobian derivatives:
$$
\mu_{\mathrm{eff}}(V_G, E) = \frac{\mu_{\mathrm{perp}}(V_G)}{\sqrt{1 + (\mu_{\mathrm{perp}}(V_G) E / v_{\mathrm{sat}})^2}}, \qquad \mu_{\mathrm{perp}}(V_G) = \frac{\mu_n}{1 + \theta_{\mathrm{mob}} V_T \ln\left(1 + e^{(V_G - \Delta\Phi)/V_T}\right)}
$$
7. Adaptive continuation with state rollback in both $V_{DS}$ and $V_{GS}$, automated coarse/medium/fine mesh convergence, 1D Pao–Sah / contact-screened analytical compact model benchmarking (`--compare-compact`), and automated COMSOL-versus-DEVSIM JSON/CSV comparison (`--compare-comsol`).

---

## 11. Frozen COMSOL-versus-DEVSIM baseline specification

The frozen comparison package exported to `output/comsol_devsim_baseline.json` records:

1. Geometry and dimensions: 10 nm channel, 15 nm source/drain extensions, 0.7 nm MoS₂ numerical thickness, 3 nm HfO₂, 10 nm SiO₂ substrate, and planar top-gate / vertical source-drain contact coordinates.
2. Material constants: temperature ($300\ \mathrm{K}$), permittivities ($\kappa_{\mathrm{ox}}=25$, $\kappa_{\mathrm{box}}=3.9$, $\kappa_{\mathrm{ch}}=4.2$), mobility ($6\ \mathrm{cm^2/(V\cdot s)}$, Pelagalli 2020 aligned), sheet doping ($1.05\times 10^{11}\ \mathrm{cm^{-2}}$, equivalent to $N_D = 1.5\times 10^{18}\ \mathrm{cm^{-3}}$ over $t_{\mathrm{ch}} = 0.7\ \mathrm{nm}$), effective mass ($0.5\,m_0$), $N_{2D}$, electron affinity ($5.0\ \mathrm{eV}$), SRH lifetime ($1.5\ \mathrm{ns}$), gate work function ($4.05\ \mathrm{eV}$), and S/D metal work function ($5.1\ \mathrm{eV}$).
3. Physics: electrostatics, Scharfetter–Gummel electron continuity, ideal ohmic contacts ($R_c = 0$), and identical bias definitions.
4. Mesh policy: coarse ($555$ solved nodes), medium ($2233$ solved nodes), and fine ($8003$ solved nodes) meshes with documented refinement locations and convergence metrics.
5. Solver tolerances: absolute/relative residual targets, continuation step limits, and convergence criteria.
6. Bias points: zero-bias equilibrium, equilibrium gate continuation ($0 \to 0.1\ \mathrm{V}$), $V_{DS}=1\ \mathrm{mV}$ transport and gate sweep ($-0.1 \to +0.2\ \mathrm{V}$), and $V_{DS}$ continuation from $1\ \mathrm{mV}$ to $0.5\ \mathrm{V}$ with every accepted step recorded.
7. Outputs: convergence status, potential extrema, sheet-density extrema, terminal current, continuity/flux error, space-charge $L_2$ norm, and 1D channel spatial profiles ($x$, $\phi(x)$, $n_s(x)$) at the benchmark operating points.

---

## 12. VTK Geometry Export and Open-Source Visualization

The simulation includes a native, open-source pipeline to export and visualize the resulting 2D device geometry, finite-volume mesh, dielectric interfaces, and contact nodes:

1. **Native DEVSIM VTK Export (`write_devices`)**:
   - Calling `sim.export_vtk_geometry()` or using the `--plot-geometry` flag invokes DEVSIM's built-in `devsim.write_devices(file="output/mos2_fet_geometry", type="vtk")`.
   - DEVSIM outputs a standard VTK XML multiblock manifest (`output/mos2_fet_geometry.vtm`) and five individual unstructured grid files (`output/mos2_fet_geometry_0.vtu` through `output/mos2_fet_geometry_4.vtu`) corresponding to the five physical regions (`ambient`, `substrate`, `channel`, `gate_oxide`, `gate_electrode`).
   - The `.vtu` files contain the exact node points, triangular finite-volume cells (`types = 5`), and point-data arrays including `AtContactNode`, `NodeVolume`, `Potential`, and `Electrons`.

2. **Open-Source Standard-Library Parser**:
   - The parser (`parse_vtu_file`) is implemented using only Python standard library modules (`xml.etree.ElementTree`, `base64`, `struct`, `zlib`) and `numpy`.
   - It decodes zlib-compressed base64 binary streams without requiring heavy proprietary or third-party C++ bindings.

3. **Dual-Format Publication-Quality Rendering (PNG & SVG)**:
   - `render_vtk_device_geometry()` generates both a high-resolution 300 DPI raster image (`output/mos2_fet_geometry.png`) and an infinite-resolution vector file (`output/mos2_fet_geometry.svg`).
   - The figure presents three synchronized, publication-quality panels:
     - **Panel 1 (Full Cross-Section)**: The entire $x \in [-16, 26]\ \mathrm{nm}$, $y \in [-10, 4.7]\ \mathrm{nm}$ domain with distinct semiconductor-standard material colors, full Voronoi-dual triangular mesh wireframe, top gate electrode, and contact annotations.
     - **Panel 2 (Zoomed Channel & Stack)**: High-resolution view of the $0.7\ \mathrm{nm}$ monolayer $\mathrm{MoS_2}$ channel, $15\ \mathrm{nm}$ source/drain underlap extensions, high-$\kappa$ $\mathrm{HfO_2}$ gate dielectric, and a calibrated dimension arrow for the $L_{\mathrm{ch}} = 10\ \mathrm{nm}$ intrinsic channel.
     - **Panel 3 (Source Injection Boundary Detail)**: High-magnification detail of the $x = -15\ \mathrm{nm}$ vertical boundary, highlighting the 5 contact nodes where Dirichlet and self-consistent internal circuit-coupled contact resistance $R_c$ boundary conditions are applied.

4. **Interactive 3D Tool Compatibility**:
   - The intermediate `.vtm` and `.vtu` files remain fully intact and can be directly opened in open-source scientific visualization suites such as ParaView, VisIt, or PyVista for 3D exploration and post-processing.
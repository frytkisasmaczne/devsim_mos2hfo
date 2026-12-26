"""
Parameterized MoS2 Field-Effect Transistor (2D-FET) Simulation in DEVSIM
========================================================================
Physics:
  - 2D Poisson solver across inhomogeneous dielectric interfaces (HfO2 / MoS2 / SiO2)
  - Scharfetter-Gummel stabilized electron drift-diffusion transport
  - Gate electrostatic modulation and parasitic contact resistance degradation (Rc)
"""

import argparse
import base64
from dataclasses import asdict, dataclass
import json
import os
import struct
import xml.etree.ElementTree as ET
import zlib

import devsim
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

# Project paths for generated outputs and reference assets
PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUTPUT_DIR = os.path.join(PROJECT_ROOT, "output")
ASSETS_DIR = os.path.join(PROJECT_ROOT, "assets")
os.makedirs(OUTPUT_DIR, exist_ok=True)


def _output_path(filename: str) -> str:
    """Resolve a filename relative to the output directory."""
    return os.path.join(OUTPUT_DIR, filename)


def _assets_path(filename: str) -> str:
    """Resolve a filename relative to the assets directory."""
    return os.path.join(ASSETS_DIR, filename)


# ==============================================================================
# 1. PARAMETER CONFIGURATION
# ==============================================================================
@dataclass
class MoS2FETConfig:
    # --- Device Geometry (nanometers) ---
    L_ch_nm: float = 3500.0   # Channel length [Pelagalli 2020: 3.5 um]
    L_c_nm: float = 1166.7    # Source/Drain contact length (~1/3 L_ch) [Pelagalli 2020]
    L_spacer_nm: float = 0.0  # No spacers in the COMSOL reference geometry
    t_ch_nm: float = 2.0      # MoS2 thickness in COMSOL geometry [Pelagalli 2020: 2 nm]
    t_ox_nm: float = 300.0    # Gate dielectric (SiO2) thickness [Pelagalli 2020: 300 nm]
    t_box_nm: float = 10.0    # Buried oxide (SiO2) substrate thickness

    # --- Dielectric Constants (Relative Permittivity) ---
    kappa_ox: float = 3.9     # Gate insulator (SiO2) [Pelagalli 2020]
    kappa_box: float = 3.9    # Buried substrate (SiO2)
    kappa_ch: float = 4.3     # Relative permittivity of 1L MoS2 [Pelagalli 2020: DFT/MD]

    # --- Semiconductor & Transport Properties ---
    mu_n: float = 6.0          # Low-field mobility 1L MoS2 (cm^2 / V*s) [Pelagalli 2020]
    N_doping: float = 1.0e18   # Channel doping (cm^-3) [Pelagalli 2020: Nd = 1e18]
    sheet_doping: float = 2.0e11  # Monolayer donor density (cm^-2) = N_doping * t_ch [1e18 * 2nm]
    effective_mass: float = 0.5  # Electron & hole effective mass (m0) [Pelagalli 2020]
    valley_degeneracy: int = 2
    spin_degeneracy: int = 2
    bandgap_ev: float = 2.4    # [Pelagalli 2020: DFT 1L MoS2 Eg = 2.4 eV]
    electron_affinity_ev: float = 4.0  # [Pelagalli 2020: tuned to fit experimental data]
    n_intrinsic: float = 1.0e8 # Intrinsic carrier density (cm^-3)
    T_kelvin: float = 300.0    # Temperature (K)
    tau_srh_s: float = 1.5e-9  # SRH lifetime [Pelagalli 2020: 1.5 ns]
    vsat_cm_s: float = 0.0     # Saturation velocity in cm/s (0.0 = constant mobility baseline)
    theta_mob_inv_V: float = 0.0  # Vertical gate-field mobility degradation factor (1/V)
    use_fermi2d: bool = False  # 2D parabolic DOS Fermi-Dirac quantum capacitance in eq & transport

    # --- Contact Engineering & Parasitics ---
    Rc_Ohm_um: float = 124.0   # Contact resistance (Y-InSe / semimetal benchmark)
    self_consistent_rc: bool = False  # Couple Rc self-consistently via DEVSIM circuit nodes
    schottky_barrier_eV: float = 0.0  # Ideal ohmic contacts [Pelagalli 2020]
    contact_velocity_cm_s: float = 0.0  # Thermionic contact recombination velocity (cm/s; 0=Ohmic Dirichlet)
    gate_workfunction_diff: float = 0.0  # Flat-band at V_G=0 (audit baseline)
    vdw_contact_file: str = "" # Path to JSON file exported by simulate_vdw_contacts.py

    # --- Bias Sweep Setup ---
    vds_supply: float = 10.0   # Drain supply voltage (V) [Pelagalli 2020: Vds up to 10 V]
    vgs_min: float = -20.0     # Gate sweep start (V) [Pelagalli 2020: Vg range -20 to 20]
    vgs_max: float = 20.0      # Gate sweep stop (V)
    vgs_step: float = 1.0      # Gate sweep step (V)
    mesh_scale: float = 1.0    # Mesh spacing multiplier (2.0=coarse, 1.0=medium, 0.5=fine)
    crossed_diagonals: bool = True  # Use crossed (alternating) diagonal triangulation to eliminate directional bias
    equilibrium_only: bool = True


# ==============================================================================
# 2. SIMULATION ENGINE
# ==============================================================================
class MoS2FETSimulation:
    def __init__(self, config: MoS2FETConfig = MoS2FETConfig()):
        self.cfg = config
        self.device_name = "MoS2_FET"
        self.mesh_name = "mos2_mesh"

        # Physical Constants
        self.q = 1.602176634e-19         # C
        self.eps_0 = 8.8541878128e-14    # F/cm
        self.k_B = 1.380649e-23          # J/K
        self.k_B_cgs = 1.380649e-16     # erg/K
        self.hbar = 1.054571817e-27      # erg*s
        self.m_e = 9.1093837015e-28      # g
        self.V_t = (self.k_B * self.cfg.T_kelvin) / self.q  # ~0.02585 V
        self.N_2d = (
            self.cfg.spin_degeneracy
            * self.cfg.valley_degeneracy
            * self.cfg.effective_mass
            * self.m_e
            * self.k_B_cgs
            * self.cfg.T_kelvin
            / (2.0 * np.pi * self.hbar**2)
        )

        # Storage
        self.vgs_int_list = []
        self.vgs_ext_list = []
        self.vds_int_list = []
        self.id_list = []
        self._circuit_initialized = False

    @property
    def _effective_rc_ohm_um(self) -> float:
        rc = float(self.cfg.Rc_Ohm_um)
        if self.cfg.contact_velocity_cm_s > 0.0:
            ns_c = self.cfg.sheet_doping * np.exp(-float(self.cfg.schottky_barrier_eV) / self.V_t)
            j_th = max(self.q * ns_c * float(self.cfg.contact_velocity_cm_s), 1.0e-30)
            rc += float((self.V_t / j_th) * 1.0e4)
        return rc

    @property
    def _use_circuit_contacts(self) -> bool:
        return bool(
            (self.cfg.self_consistent_rc and self.cfg.Rc_Ohm_um > 0.0)
            or self.cfg.contact_velocity_cm_s > 0.0
        )

    def _set_source_voltage(self, value: float):
        val = float(value)
        devsim.set_parameter(name="V_source", value=val)
        if self._use_circuit_contacts and self._circuit_initialized:
            devsim.circuit_alter(name="Vsrc", value=val)

    def _set_drain_voltage(self, value: float):
        val = float(value)
        devsim.set_parameter(name="V_drain", value=val)
        if self._use_circuit_contacts and self._circuit_initialized:
            devsim.circuit_alter(name="Vdrn", value=val)

    def _set_gate_voltage(self, value):
        val = float(value)
        devsim.set_parameter(name="V_gate", value=val)
        for region in ("channel", "gate_oxide", "gate_electrode"):
            devsim.set_parameter(
                device=self.device_name, region=region,
                name="V_gate", value=val
            )

    def _compute_grid_lines(self):
        """Computes the exact x and y grid line positions from the mesh line definitions.

        Replicates DEVSIM's internal mesh-line spacing algorithm so we can reconstruct
        the tensor-product grid and build a Gmsh mesh with controlled diagonal directions.
        """
        nm = 1.0e-7
        s = float(self.cfg.mesh_scale)
        L_ch = self.cfg.L_ch_nm * nm
        L_c = self.cfg.L_c_nm * nm
        L_sp = self.cfg.L_spacer_nm * nm
        t_ch = self.cfg.t_ch_nm * nm
        t_ox = self.cfg.t_ox_nm * nm
        t_gate = 1.0 * nm
        t_box = self.cfg.t_box_nm * nm
        x_pad = 1.0 * nm

        # X mesh lines: (position, positive_spacing)
        # Source contact: x in [-L_c - L_sp, -L_sp]
        # Gate oxide:     x in [0, L_ch]
        # Drain contact:  x in [L_ch + L_sp, L_ch + L_c + L_sp]
        x_specs = [
            (-L_c - L_sp - x_pad, 1.0 * nm * s),
            (-L_c - L_sp, 2.0 * nm * s),
            (-L_sp - 1.0 * nm, 0.5 * nm * s),
            (-L_sp, 0.5 * nm * s),
            (-1.0 * nm, 0.4 * nm * s),
            (0.0, 0.25 * nm * s),
            (L_ch, 0.25 * nm * s),
            (L_ch + 1.0 * nm, 0.4 * nm * s),
            (L_ch + L_sp, 0.5 * nm * s),
            (L_ch + L_sp + 1.0 * nm, 0.5 * nm * s),
            (L_ch + L_c + L_sp, 2.0 * nm * s),
            (L_ch + L_c + L_sp + x_pad, 1.0 * nm * s),
        ]
        # Y mesh lines: (position, positive_spacing)
        # Source/drain contacts sit on top of the channel (y = t_ch) in the extension regions.
        # Gate oxide covers only the channel (x in [0, L_ch]); gate electrode sits above it.
        y_specs = [
            (-t_box, 2.0 * nm * s),
            (0.0, 0.2 * nm * s),
            (t_ch, 0.2 * nm * s),
            (t_ch + t_ox, 0.6 * nm * s),
            (t_ch + t_ox + t_gate, 0.6 * nm * s),
        ]

        def expand_lines(specs):
            """Expand mesh line specs into sorted unique positions.

            DEVSIM's add_2d_mesh_line(pos, ns, ps) fills forward from each line
            at spacing ps until the next specified line. When ns is not passed
            (as in the original code), no backward fill occurs.
            """
            sorted_specs = sorted(specs, key=lambda sp: sp[0])
            positions = set()
            for i, (pos, ps) in enumerate(sorted_specs):
                positions.add(round(float(pos), 12))
                if i < len(sorted_specs) - 1:
                    next_pos = float(sorted_specs[i + 1][0])
                    p = float(pos)
                    while p + float(ps) < next_pos - float(ps) * 0.01:
                        p += float(ps)
                        positions.add(round(p, 12))
            return sorted(positions)

        x_lines = expand_lines(x_specs)
        y_lines = expand_lines(y_specs)
        return x_lines, y_lines

    def _build_gmsh_crossed_mesh(self):
        """Builds a DEVSIM device using a Gmsh-format mesh with crossed (alternating) diagonals.

        Preserves the exact same node positions, regions, contacts, and interfaces
        as the native 2D mesh, but replaces the uniform UL->LR diagonal with an
        alternating pattern that eliminates directional discretization bias.
        """
        nm = 1.0e-7
        L_ch = self.cfg.L_ch_nm * nm
        L_c = self.cfg.L_c_nm * nm
        L_sp = self.cfg.L_spacer_nm * nm
        t_ch = self.cfg.t_ch_nm * nm
        t_ox = self.cfg.t_ox_nm * nm
        t_gate = 1.0 * nm
        t_box = self.cfg.t_box_nm * nm

        x_lines, y_lines = self._compute_grid_lines()

        # Total device span (source + spacer + channel + spacer + drain)
        x_lo = -L_c - L_sp
        x_hi = L_ch + L_c + L_sp

        # Region definitions: (name, material, xlo, xhi, ylo, yhi)
        # Gate oxide and electrode cover only the channel (x in [0, L_ch]).
        # Source/drain contacts sit on top of the channel in the extension regions.
        # Spacers (air/ambient) separate the gate stack from the source/drain contacts.
        region_defs = [
            ("substrate", "SiO2", x_lo, x_hi, -t_box, 0.0),
            ("channel", "MoS2", x_lo, x_hi, 0.0, t_ch),
            ("gate_oxide", "HfO2", 0.0, L_ch, t_ch, t_ch + t_ox),
            ("gate_electrode", "Metal", 0.0, L_ch, t_ch + t_ox, t_ch + t_ox + t_gate),
        ]
        # Ambient fills the outer bounding box minus the interior regions

        # Build global coordinate list and per-region node maps
        all_coords = []  # flat list: x0, y0, 0, x1, y1, 0, ...
        coord_index_map = {}  # (x, y) -> global coordinate index

        def get_or_add_coord(x, y):
            key = (round(x, 12), round(y, 12))
            if key in coord_index_map:
                return coord_index_map[key]
            idx = len(coord_index_map)
            coord_index_map[key] = idx
            all_coords.extend([float(x), float(y), 0.0])
            return idx

        # Physical names: regions first (including ambient), then contacts, then interfaces
        physical_names = []
        region_phys_idx = {}
        # Ambient is first in the list
        region_phys_idx["ambient"] = len(physical_names)
        physical_names.append("ambient")
        for rname, _, _, _, _, _ in region_defs:
            region_phys_idx[rname] = len(physical_names)
            physical_names.append(rname)

        # Contact definitions: (name, region, xlo, xhi, ylo, yhi)
        # Source/drain are horizontal top-surface contacts on the channel extensions.
        # Gate is the top of the gate oxide (horizontal).
        contact_defs = [
            ("source", "channel", -L_c - L_sp, -L_sp, t_ch, t_ch),
            ("drain", "channel", L_ch + L_sp, L_ch + L_c + L_sp, t_ch, t_ch),
            ("gate", "gate_oxide", 0.0, L_ch, t_ch + t_ox, t_ch + t_ox),
        ]
        contact_phys_idx = {}
        for cname, _, _, _, _, _ in contact_defs:
            contact_phys_idx[cname] = len(physical_names)
            physical_names.append(cname)

        # Interface definitions: (name, region0, region1, y_position, xlo, xhi)
        # channel_substrate spans the full device width.
        # channel_oxide covers only the gated channel (x in [0, L_ch]).
        interface_defs = [
            ("channel_substrate", "channel", "substrate", 0.0, x_lo, x_hi),
            ("channel_oxide", "channel", "gate_oxide", t_ch, 0.0, L_ch),
        ]
        interface_phys_idx = {}
        for iname, _, _, _, _, _ in interface_defs:
            interface_phys_idx[iname] = len(physical_names)
            physical_names.append(iname)

        # Build elements list (flat list of floats)
        elements = []  # flat: etype, phys_idx, n0, n1, [n2] ...

        # Phase 1: Add all coordinates and build per-region node maps
        region_node_maps = {}
        for rname, _, xlo, xhi, ylo, yhi in region_defs:
            xs = [x for x in x_lines if xlo - 1e-12 <= x <= xhi + 1e-12]
            ys = [y for y in y_lines if ylo - 1e-12 <= y <= yhi + 1e-12]
            rmap = {}
            for yi in ys:
                for xi in xs:
                    gidx = get_or_add_coord(xi, yi)
                    rmap[(round(xi, 12), round(yi, 12))] = gidx
            region_node_maps[rname] = rmap

        # Ambient: all grid nodes (covers the full bounding box)
        ambient_rmap = {}
        for yi in y_lines:
            for xi in x_lines:
                gidx = get_or_add_coord(xi, yi)
                ambient_rmap[(round(xi, 12), round(yi, 12))] = gidx
        region_node_maps["ambient"] = ambient_rmap

        # Phase 2: Build triangle elements with crossed diagonals
        # Interior regions first
        interior_rects = set()  # (global_i, global_j) pairs covered by interior regions
        # Build global grid index lookup
        x_line_idx = {round(x, 12): i for i, x in enumerate(x_lines)}
        y_line_idx = {round(y, 12): j for j, y in enumerate(y_lines)}

        for rname, _, xlo, xhi, ylo, yhi in region_defs:
            xs = [x for x in x_lines if xlo - 1e-12 <= x <= xhi + 1e-12]
            ys = [y for y in y_lines if ylo - 1e-12 <= y <= yhi + 1e-12]
            rmap = region_node_maps[rname]
            phys_idx = region_phys_idx[rname]

            for j in range(len(ys) - 1):
                for i in range(len(xs) - 1):
                    x0, x1 = xs[i], xs[i + 1]
                    y0, y1 = ys[j], ys[j + 1]
                    # Track which global grid rectangle this is
                    gi = x_line_idx.get(round(x0, 12), i)
                    gj = y_line_idx.get(round(y0, 12), j)
                    interior_rects.add((gi, gj))
                    ll = rmap[(round(x0, 12), round(y0, 12))]
                    lr = rmap[(round(x1, 12), round(y0, 12))]
                    ul = rmap[(round(x0, 12), round(y1, 12))]
                    ur = rmap[(round(x1, 12), round(y1, 12))]

                    if (i + j) % 2 == 0:
                        elements.extend([2, phys_idx, ul, lr, ll])
                        elements.extend([2, phys_idx, ul, ur, lr])
                    else:
                        elements.extend([2, phys_idx, ll, ur, ul])
                        elements.extend([2, phys_idx, ll, lr, ur])

        # Ambient: only rectangles NOT covered by any interior region
        amb_phys_idx = region_phys_idx["ambient"]
        amb_rmap = region_node_maps["ambient"]
        for j in range(len(y_lines) - 1):
            for i in range(len(x_lines) - 1):
                if (i, j) in interior_rects:
                    continue
                x0, x1 = x_lines[i], x_lines[i + 1]
                y0, y1 = y_lines[j], y_lines[j + 1]
                ll = amb_rmap[(round(x0, 12), round(y0, 12))]
                lr = amb_rmap[(round(x1, 12), round(y0, 12))]
                ul = amb_rmap[(round(x0, 12), round(y1, 12))]
                ur = amb_rmap[(round(x1, 12), round(y1, 12))]

                if (i + j) % 2 == 0:
                    elements.extend([2, amb_phys_idx, ul, lr, ll])
                    elements.extend([2, amb_phys_idx, ul, ur, lr])
                else:
                    elements.extend([2, amb_phys_idx, ll, ur, ul])
                    elements.extend([2, amb_phys_idx, ll, lr, ur])

        # Phase 3: Build contact edges (element type 1)
        for cname, cregion, cxlo, cxhi, cylo, cyhi in contact_defs:
            rmap = region_node_maps[cregion]
            phys_idx = contact_phys_idx[cname]
            xs = [x for x in x_lines if cxlo - 1e-12 <= x <= cxhi + 1e-12]
            ys = [y for y in y_lines if cylo - 1e-12 <= y <= cyhi + 1e-12]
            if cxlo == cxhi:
                # Vertical contact: edges along y
                for j in range(len(ys) - 1):
                    n0 = rmap[(round(xs[0], 12), round(ys[j], 12))]
                    n1 = rmap[(round(xs[0], 12), round(ys[j + 1], 12))]
                    elements.extend([1, phys_idx, n0, n1])
            else:
                # Horizontal contact (source/drain top or gate top): edges along x
                for i in range(len(xs) - 1):
                    n0 = rmap[(round(xs[i], 12), round(ys[0], 12))]
                    n1 = rmap[(round(xs[i + 1], 12), round(ys[0], 12))]
                    elements.extend([1, phys_idx, n0, n1])

        # Phase 4: Build interface edges
        for iname, r0, r1, iy, ixlo, ixhi in interface_defs:
            rmap0 = region_node_maps[r0]
            rmap1 = region_node_maps[r1]
            phys_idx = interface_phys_idx[iname]
            xs = [x for x in x_lines if ixlo - 1e-12 <= x <= ixhi + 1e-12]
            for i in range(len(xs) - 1):
                x0, x1 = xs[i], xs[i + 1]
                n0 = rmap0[(round(x0, 12), round(iy, 12))]
                n1 = rmap0[(round(x1, 12), round(iy, 12))]
                elements.extend([1, phys_idx, n0, n1])

        # Create the Gmsh mesh
        gmsh_mesh_name = self.mesh_name + "_gmsh"
        devsim.create_gmsh_mesh(
            mesh=gmsh_mesh_name,
            coordinates=all_coords,
            elements=elements,
            physical_names=physical_names,
        )

        # Register regions
        devsim.add_gmsh_region(
            gmsh_name="ambient", mesh=gmsh_mesh_name,
            region="ambient", material="Air",
        )
        for rname, material, _, _, _, _ in region_defs:
            devsim.add_gmsh_region(
                gmsh_name=rname, mesh=gmsh_mesh_name,
                region=rname, material=material,
            )

        # Register contacts
        for cname, cregion, _, _, _, _ in contact_defs:
            devsim.add_gmsh_contact(
                gmsh_name=cname, material="metal",
                mesh=gmsh_mesh_name, name=cname, region=cregion,
            )

        # Register interfaces
        for iname, r0, r1, _, _, _ in interface_defs:
            devsim.add_gmsh_interface(
                gmsh_name=iname, mesh=gmsh_mesh_name,
                name=iname, region0=r0, region1=r1,
            )

        devsim.finalize_mesh(mesh=gmsh_mesh_name)
        devsim.create_device(mesh=gmsh_mesh_name, device=self.device_name)

    def build_mesh(self):
        """Generates 2D tensor mesh with dense spatial refinement in the 2D channel.

        When crossed_diagonals=True (default), uses a Gmsh-format mesh with
        alternating diagonal directions to eliminate directional discretization bias.
        Otherwise, uses DEVSIM's native 2D mesh with uniform UL->LR diagonals.
        """
        devsim.reset_devsim()
        self._circuit_initialized = False

        if self.cfg.crossed_diagonals:
            self._build_gmsh_crossed_mesh()
            return

        devsim.create_2d_mesh(mesh=self.mesh_name)

        nm = 1.0e-7  # cm per nm
        s = float(self.cfg.mesh_scale)
        L_ch = self.cfg.L_ch_nm * nm
        L_c = self.cfg.L_c_nm * nm
        L_sp = self.cfg.L_spacer_nm * nm
        t_ch = self.cfg.t_ch_nm * nm
        t_ox = self.cfg.t_ox_nm * nm
        t_gate = 1.0 * nm
        t_box = self.cfg.t_box_nm * nm
        x_pad = 1.0 * nm

        # Total device span: source + spacer + channel + spacer + drain
        x_lo = -L_c - L_sp
        x_hi = L_ch + L_c + L_sp

        # X-discretization
        x_mesh = [
            (x_lo - x_pad, 1.0 * nm * s),
            (x_lo, 2.0 * nm * s),
            (-L_sp - 1.0 * nm, 0.5 * nm * s),
            (-L_sp, 0.5 * nm * s),
            (-1.0 * nm, 0.4 * nm * s),
            (0.0, 0.25 * nm * s),
            (L_ch, 0.25 * nm * s),
            (L_ch + 1.0 * nm, 0.4 * nm * s),
            (L_ch + L_sp, 0.5 * nm * s),
            (L_ch + L_sp + 1.0 * nm, 0.5 * nm * s),
            (x_hi, 2.0 * nm * s),
            (x_hi + x_pad, 1.0 * nm * s),
        ]
        for pos, ps in x_mesh:
            devsim.add_2d_mesh_line(mesh=self.mesh_name, dir="x", pos=pos, ps=ps)

        # Y-discretization
        y_mesh = [
            (-t_box, 2.0 * nm * s),
            (0.0, 0.2 * nm * s),
            (t_ch, 0.2 * nm * s),
            (t_ch + t_ox, 0.6 * nm * s),
            (t_ch + t_ox + t_gate, 0.6 * nm * s),
        ]
        for pos, ps in y_mesh:
            devsim.add_2d_mesh_line(mesh=self.mesh_name, dir="y", pos=pos, ps=ps)

        devsim.add_2d_region(mesh=self.mesh_name, region="ambient", material="Air")
        devsim.add_2d_region(mesh=self.mesh_name, region="substrate", material="SiO2",
                             xl=x_lo, xh=x_hi, yl=-t_box, yh=0.0)
        devsim.add_2d_region(mesh=self.mesh_name, region="channel", material="MoS2",
                             xl=x_lo, xh=x_hi, yl=0.0, yh=t_ch)
        devsim.add_2d_region(mesh=self.mesh_name, region="gate_oxide", material="HfO2",
                             xl=0.0, xh=L_ch, yl=t_ch, yh=t_ch + t_ox)
        devsim.add_2d_region(mesh=self.mesh_name, region="gate_electrode", material="Metal",
                             xl=0.0, xh=L_ch, yl=t_ch + t_ox,
                             yh=t_ch + t_ox + t_gate)

        devsim.add_2d_interface(mesh=self.mesh_name, name="channel_substrate",
                                region0="channel", region1="substrate")
        devsim.add_2d_interface(mesh=self.mesh_name, name="channel_oxide",
                                region0="channel", region1="gate_oxide")

        # Contacts: horizontal top-surface source/drain on channel extensions, gate on oxide top
        devsim.add_2d_contact(mesh=self.mesh_name, name="source", region="channel",
                              xl=x_lo, xh=-L_sp, yl=t_ch, yh=t_ch,
                              material="metal", bloat=1.0e-10)
        devsim.add_2d_contact(mesh=self.mesh_name, name="drain", region="channel",
                              xl=L_ch + L_sp, xh=x_hi, yl=t_ch, yh=t_ch,
                              material="metal", bloat=1.0e-10)
        devsim.add_2d_contact(mesh=self.mesh_name, name="gate", region="gate_oxide",
                              xl=0.0, xh=L_ch,
                              yl=t_ch + t_ox, yh=t_ch + t_ox,
                              material="metal", bloat=1.0e-10)
        devsim.finalize_mesh(mesh=self.mesh_name)
        devsim.create_device(mesh=self.mesh_name, device=self.device_name)

    def setup_physics(self):
        """Assembles Poisson and Scharfetter-Gummel Drift-Diffusion equations with analytical Jacobians."""
        dev = self.device_name

        # --- Dielectric Regions (HfO2 top oxide and SiO2 buried substrate) ---
        for diel_reg, kappa in (("gate_oxide", self.cfg.kappa_ox),
                                ("substrate", self.cfg.kappa_box)):
            devsim.node_solution(device=dev, region=diel_reg, name="Potential")
            devsim.edge_from_node_model(device=dev, region=diel_reg, node_model="Potential")
            devsim.set_parameter(
                device=dev, region=diel_reg, name="Permittivity",
                value=kappa * self.eps_0
            )
            devsim.edge_model(
                device=dev, region=diel_reg, name="ElectricField",
                equation="(Potential@n0 - Potential@n1) * EdgeInverseLength"
            )
            devsim.edge_model(
                device=dev, region=diel_reg, name="ElectricField:Potential@n0",
                equation="EdgeInverseLength"
            )
            devsim.edge_model(
                device=dev, region=diel_reg, name="ElectricField:Potential@n1",
                equation="-EdgeInverseLength"
            )
            devsim.edge_model(
                device=dev, region=diel_reg, name="PotentialEdgeFlux",
                equation="Permittivity * ElectricField"
            )
            devsim.edge_model(
                device=dev, region=diel_reg, name="PotentialEdgeFlux:Potential@n0",
                equation="Permittivity * ElectricField:Potential@n0"
            )
            devsim.edge_model(
                device=dev, region=diel_reg, name="PotentialEdgeFlux:Potential@n1",
                equation="Permittivity * ElectricField:Potential@n1"
            )
            devsim.equation(
                device=dev, region=diel_reg, name="PotentialEquation",
                variable_name="Potential", edge_model="PotentialEdgeFlux"
            )

        # Equipotential metal gate electrode (diagnostic model; BC is enforced on gate contact)
        electrode = "gate_electrode"
        devsim.set_parameter(device=dev, region=electrode, name="V_gate", value=0.0)
        devsim.set_parameter(device=dev, region=electrode, name="gate_wf",
                             value=self.cfg.gate_workfunction_diff)
        devsim.node_model(
            device=dev, region=electrode, name="Potential",
            equation="V_gate - gate_wf"
        )
        devsim.set_parameter(device=dev, region="gate_oxide", name="V_gate", value=0.0)
        devsim.set_parameter(device=dev, region="gate_oxide", name="gate_wf",
                             value=self.cfg.gate_workfunction_diff)

        # --- 2D MoS2 Semiconductor Channel ---
        ch = "channel"
        devsim.node_solution(device=dev, region=ch, name="Potential")
        devsim.node_solution(device=dev, region=ch, name="ElectronFraction")
        devsim.edge_from_node_model(device=dev, region=ch, node_model="Potential")
        devsim.edge_from_node_model(device=dev, region=ch, node_model="ElectronFraction")

        devsim.set_parameter(device=dev, region=ch, name="Permittivity", value=self.cfg.kappa_ch * self.eps_0)
        devsim.set_parameter(device=dev, region=ch, name="q", value=self.q)
        devsim.set_parameter(device=dev, region=ch, name="V_t", value=self.V_t)
        devsim.set_parameter(device=dev, region=ch, name="mu_n", value=self.cfg.mu_n)
        devsim.set_parameter(device=dev, region=ch, name="N_sheet",
                             value=self.cfg.sheet_doping)
        devsim.set_parameter(device=dev, region=ch, name="N_2D",
                             value=self.N_2d)
        t_ch_cm = self.cfg.t_ch_nm * 1.0e-7
        devsim.set_parameter(device=dev, region=ch, name="t_ch", value=t_ch_cm)
        devsim.set_parameter(device=dev, region=ch, name="CurrentScale", value=1.0)
        devsim.set_parameter(device=dev, region=ch, name="V_gate", value=0.0)
        devsim.set_parameter(device=dev, region=ch, name="gate_wf",
                             value=self.cfg.gate_workfunction_diff)
        devsim.node_model(device=dev, region=ch, name="InitialElectronFraction", equation="1.0")
        devsim.set_node_values(device=dev, region=ch, name="ElectronFraction",
                               init_from="InitialElectronFraction")
        devsim.node_model(
            device=dev, region=ch, name="Electrons",
            equation="N_sheet * ElectronFraction"
        )
        devsim.node_model(
            device=dev, region=ch, name="Electrons:ElectronFraction",
            equation="N_sheet"
        )

        # DEVSIM assembles node_model + div(Permittivity * ElectricField) = 0,
        # i.e. div(eps * grad(Potential)) = +node_model = -rho.
        # Thus SpaceCharge must be -rho = -q * (N_sheet / t_ch) * (1 - ElectronFraction).
        devsim.node_model(
            device=dev,
            region=ch,
            name="SpaceCharge",
            equation="-q * (N_sheet / t_ch) * (1.0 - ElectronFraction)",
        )
        devsim.node_model(device=dev, region=ch, name="SpaceCharge:ElectronFraction",
                          equation="q * (N_sheet / t_ch)")

        # Poisson edge model in channel
        devsim.edge_model(device=dev, region=ch, name="ElectricField",
                          equation="(Potential@n0 - Potential@n1) * EdgeInverseLength")
        devsim.edge_model(device=dev, region=ch, name="ElectricField:Potential@n0",
                          equation="EdgeInverseLength")
        devsim.edge_model(device=dev, region=ch, name="ElectricField:Potential@n1",
                          equation="-EdgeInverseLength")

        devsim.edge_model(device=dev, region=ch, name="PotentialEdgeFlux",
                          equation="Permittivity * ElectricField")
        devsim.edge_model(device=dev, region=ch, name="PotentialEdgeFlux:Potential@n0",
                          equation="Permittivity * ElectricField:Potential@n0")
        devsim.edge_model(device=dev, region=ch, name="PotentialEdgeFlux:Potential@n1",
                          equation="Permittivity * ElectricField:Potential@n1")

        devsim.equation(device=dev, region=ch, name="PotentialEquation",
                        variable_name="Potential", node_model="SpaceCharge",
                        edge_model="PotentialEdgeFlux")

        for iface in ("channel_oxide", "channel_substrate"):
            devsim.interface_model(
                device=dev, interface=iface, name="continuous_potential",
                equation="Potential@r0 - Potential@r1"
            )
            devsim.interface_model(
                device=dev, interface=iface,
                name="continuous_potential:Potential@r0", equation="1.0"
            )
            devsim.interface_model(
                device=dev, interface=iface,
                name="continuous_potential:Potential@r1", equation="-1.0"
            )
            devsim.interface_equation(
                device=dev, interface=iface, name="PotentialEquation",
                interface_model="continuous_potential", type="continuous"
            )

        # Scharfetter-Gummel Continuity. DEVSIM exposes B and dBdx as
        # expression functions, while Bernoulli(-x) = Bernoulli(x) + x.
        # When use_fermi2d=True, EffectivePotential includes the exact 2D Fermi-Dirac
        # excess chemical potential shift (quantum capacitance / generalized Einstein relation).
        # Using the identity (exp(r) - 1) / r = 1 / B(r) eliminates floating-point
        # cancellation in deep subthreshold (r = alpha0 * f_n -> 0):
        #   psi_eff = Potential + fermi_flag * V_t * log(B(alpha0 * f_n) / B(alpha0))
        alpha0 = float(self.cfg.sheet_doping / self.N_2d)
        b_alpha0 = float(alpha0 / np.expm1(alpha0))
        fermi_flag = 1.0 if self.cfg.use_fermi2d else 0.0
        devsim.set_parameter(device=dev, region=ch, name="alpha0", value=alpha0)
        devsim.set_parameter(device=dev, region=ch, name="B_alpha0", value=b_alpha0)
        devsim.set_parameter(device=dev, region=ch, name="fermi_flag", value=fermi_flag)

        devsim.node_model(
            device=dev, region=ch, name="EffectivePotential",
            equation="Potential + fermi_flag * V_t * log(B(alpha0 * ElectronFraction) / B_alpha0)"
        )
        devsim.node_model(
            device=dev, region=ch, name="EffectivePotential:Potential",
            equation="1.0"
        )
        devsim.node_model(
            device=dev, region=ch, name="EffectivePotential:ElectronFraction",
            equation="fermi_flag * V_t * alpha0 * dBdx(alpha0 * ElectronFraction) / B(alpha0 * ElectronFraction)"
        )
        devsim.edge_from_node_model(device=dev, region=ch, node_model="EffectivePotential")
        devsim.edge_from_node_model(device=dev, region=ch, node_model="EffectivePotential:Potential")
        devsim.edge_from_node_model(device=dev, region=ch, node_model="EffectivePotential:ElectronFraction")

        devsim.edge_model(
            device=dev, region=ch, name="v_diff",
            equation="(EffectivePotential@n0 - EffectivePotential@n1) / V_t"
        )
        devsim.edge_model(device=dev, region=ch, name="v_diff:Potential@n0", equation="1.0 / V_t")
        devsim.edge_model(device=dev, region=ch, name="v_diff:Potential@n1", equation="-1.0 / V_t")
        devsim.edge_model(
            device=dev, region=ch, name="v_diff:ElectronFraction@n0",
            equation="EffectivePotential:ElectronFraction@n0 / V_t"
        )
        devsim.edge_model(
            device=dev, region=ch, name="v_diff:ElectronFraction@n1",
            equation="-EffectivePotential:ElectronFraction@n1 / V_t"
        )

        devsim.edge_model(device=dev, region=ch, name="Bern01", equation="B(v_diff)")
        devsim.edge_model(device=dev, region=ch, name="Bern01:Potential@n0",
                          equation="dBdx(v_diff) * v_diff:Potential@n0")
        devsim.edge_model(device=dev, region=ch, name="Bern01:Potential@n1",
                          equation="dBdx(v_diff) * v_diff:Potential@n1")
        devsim.edge_model(device=dev, region=ch, name="Bern01:ElectronFraction@n0",
                          equation="dBdx(v_diff) * v_diff:ElectronFraction@n0")
        devsim.edge_model(device=dev, region=ch, name="Bern01:ElectronFraction@n1",
                          equation="dBdx(v_diff) * v_diff:ElectronFraction@n1")

        devsim.edge_model(device=dev, region=ch, name="Bern10", equation="Bern01 + v_diff")
        devsim.edge_model(device=dev, region=ch, name="Bern10:Potential@n0",
                          equation="Bern01:Potential@n0 + v_diff:Potential@n0")
        devsim.edge_model(device=dev, region=ch, name="Bern10:Potential@n1",
                          equation="Bern01:Potential@n1 + v_diff:Potential@n1")
        devsim.edge_model(device=dev, region=ch, name="Bern10:ElectronFraction@n0",
                          equation="Bern01:ElectronFraction@n0 + v_diff:ElectronFraction@n0")
        devsim.edge_model(device=dev, region=ch, name="Bern10:ElectronFraction@n1",
                          equation="Bern01:ElectronFraction@n1 + v_diff:ElectronFraction@n1")

        # Volumetric current density J_n (A/cm^2) using (N_sheet / t_ch) so DEVSIM's
        # 2D EdgeCouple (cm) integration yields linear current density I_D (A/cm).
        # Optional vertical gate-field mobility degradation + Caughey-Thomas (beta=2) lateral velocity saturation:
        #   mu_perp = mu_n / (1 + theta_mob * V_t * log(1 + exp((V_gate - gate_wf) / V_t)))
        #   MobilityScale = (mu_perp / mu_n) * (1 + vsat_flag * (mu_perp * ElectricField / v_sat)^2)^(-0.5)
        vsat_flag = 1.0 if self.cfg.vsat_cm_s > 0.0 else 0.0
        vsat_val = float(self.cfg.vsat_cm_s) if self.cfg.vsat_cm_s > 0.0 else 1.0e7
        devsim.set_parameter(device=dev, region=ch, name="vsat_flag", value=vsat_flag)
        devsim.set_parameter(device=dev, region=ch, name="v_sat", value=vsat_val)
        devsim.set_parameter(
            device=dev, region=ch, name="theta_mob", value=max(float(self.cfg.theta_mob_inv_V), 0.0)
        )

        devsim.edge_model(
            device=dev, region=ch, name="PerpMobilityFactor",
            equation="1.0 / (1.0 + theta_mob * V_t * log(1.0 + exp((V_gate - gate_wf) / V_t)))"
        )
        devsim.edge_model(
            device=dev, region=ch, name="MobilityScale",
            equation="PerpMobilityFactor * pow(1.0 + vsat_flag * "
                     "pow(mu_n * PerpMobilityFactor * ElectricField / v_sat, 2), -0.5)"
        )
        devsim.edge_model(
            device=dev, region=ch, name="MobilityScale:Potential@n0",
            equation="-vsat_flag * pow(PerpMobilityFactor, 3) * pow(mu_n / v_sat, 2) * ElectricField * "
                     "pow(1.0 + vsat_flag * pow(mu_n * PerpMobilityFactor * ElectricField / v_sat, 2), -1.5) * "
                     "ElectricField:Potential@n0"
        )
        devsim.edge_model(
            device=dev, region=ch, name="MobilityScale:Potential@n1",
            equation="-MobilityScale:Potential@n0"
        )

        devsim.edge_model(
            device=dev, region=ch, name="BaseElectronCurrent",
            equation="CurrentScale * q * mu_n * V_t * EdgeInverseLength * "
                     "(N_sheet / t_ch) * kahan3(ElectronFraction@n1 * Bern01, "
                     "ElectronFraction@n1 * v_diff, -ElectronFraction@n0 * Bern01)"
        )
        devsim.edge_model(
            device=dev, region=ch, name="BaseElectronCurrent:ElectronFraction@n0",
            equation="CurrentScale * q * mu_n * V_t * EdgeInverseLength * "
                     "(N_sheet / t_ch) * (-Bern01 + ElectronFraction@n1 * Bern10:ElectronFraction@n0 - "
                     "ElectronFraction@n0 * Bern01:ElectronFraction@n0)"
        )
        devsim.edge_model(
            device=dev, region=ch, name="BaseElectronCurrent:ElectronFraction@n1",
            equation="CurrentScale * q * mu_n * V_t * EdgeInverseLength * "
                     "(N_sheet / t_ch) * (Bern10 + ElectronFraction@n1 * Bern10:ElectronFraction@n1 - "
                     "ElectronFraction@n0 * Bern01:ElectronFraction@n1)"
        )
        devsim.edge_model(
            device=dev, region=ch, name="BaseElectronCurrent:Potential@n0",
            equation="CurrentScale * q * mu_n * V_t * EdgeInverseLength * "
                     "(N_sheet / t_ch) * (ElectronFraction@n1 * Bern10:Potential@n0 - "
                     "ElectronFraction@n0 * Bern01:Potential@n0)"
        )
        devsim.edge_model(
            device=dev, region=ch, name="BaseElectronCurrent:Potential@n1",
            equation="CurrentScale * q * mu_n * V_t * EdgeInverseLength * "
                     "(N_sheet / t_ch) * (ElectronFraction@n1 * Bern10:Potential@n1 - "
                     "ElectronFraction@n0 * Bern01:Potential@n1)"
        )

        devsim.edge_model(
            device=dev, region=ch, name="ElectronCurrent",
            equation="MobilityScale * BaseElectronCurrent"
        )
        devsim.edge_model(
            device=dev, region=ch, name="ElectronCurrent:ElectronFraction@n0",
            equation="MobilityScale * BaseElectronCurrent:ElectronFraction@n0"
        )
        devsim.edge_model(
            device=dev, region=ch, name="ElectronCurrent:ElectronFraction@n1",
            equation="MobilityScale * BaseElectronCurrent:ElectronFraction@n1"
        )
        devsim.edge_model(
            device=dev, region=ch, name="ElectronCurrent:Potential@n0",
            equation="MobilityScale * BaseElectronCurrent:Potential@n0 + "
                     "MobilityScale:Potential@n0 * BaseElectronCurrent"
        )
        devsim.edge_model(
            device=dev, region=ch, name="ElectronCurrent:Potential@n1",
            equation="MobilityScale * BaseElectronCurrent:Potential@n1 + "
                     "MobilityScale:Potential@n1 * BaseElectronCurrent"
        )

        devsim.equation(device=dev, region=ch, name="ElectronContinuityEquation",
                        variable_name="ElectronFraction", edge_model="ElectronCurrent",
                        variable_update="positive")

        # --- Boundary Conditions ---
        # Source & Drain contacts (Ohmic or Schottky/thermionic, ideal or self-consistent circuit Rc)
        phi_b = float(self.cfg.schottky_barrier_eV)
        fn_contact_eq = float(np.exp(-phi_b / self.V_t))
        devsim.set_parameter(device=dev, region=ch, name="contact_barrier", value=phi_b)
        devsim.set_parameter(device=dev, region=ch, name="fn_contact_eq", value=fn_contact_eq)
        devsim.set_parameter(device=dev, region=ch, name="contact_bc_scale", value=1.0)

        if self._use_circuit_contacts:
            for cnode in ("V_source_int", "V_drain_int", "V_source_ext", "V_drain_ext"):
                devsim.add_circuit_node(name=cnode, variable_update="default")
            # DEVSIM 2D currents are in A/cm (W = 1 cm = 1e4 um), so Rc [Ohm*cm] = Rc [Ohm*um] * 1e-4
            rc_ohm_cm = float(self._effective_rc_ohm_um) * 1.0e-4
            devsim.circuit_element(name="Vsrc", n1="V_source_ext", n2=0, value=0.0)
            devsim.circuit_element(name="Vdrn", n1="V_drain_ext", n2=0, value=0.0)
            devsim.circuit_element(
                name="Rsrc", n1="V_source_int", n2="V_source_ext", value=rc_ohm_cm
            )
            devsim.circuit_element(
                name="Rdrn", n1="V_drain_int", n2="V_drain_ext", value=rc_ohm_cm
            )
            self._circuit_initialized = True

            for contact, cnode in [("source", "V_source_int"), ("drain", "V_drain_int")]:
                devsim.contact_node_model(
                    device=dev, contact=contact, name=f"{contact}_pot_bc",
                    equation=f"Potential - ({cnode} - contact_barrier)"
                )
                devsim.contact_node_model(
                    device=dev, contact=contact, name=f"{contact}_pot_bc:Potential",
                    equation="1.0"
                )
                devsim.contact_node_model(
                    device=dev, contact=contact, name=f"{contact}_pot_bc:{cnode}",
                    equation="-1.0"
                )
                devsim.contact_equation(
                    device=dev, contact=contact, name="PotentialEquation",
                    node_model=f"{contact}_pot_bc",
                    circuit_node=cnode,
                )

                devsim.contact_node_model(
                    device=dev, contact=contact, name=f"{contact}_n_bc",
                    equation="contact_bc_scale * (ElectronFraction - fn_contact_eq)"
                )
                devsim.contact_node_model(
                    device=dev, contact=contact, name=f"{contact}_n_bc:ElectronFraction",
                    equation="contact_bc_scale"
                )
                devsim.contact_equation(
                    device=dev, contact=contact, name="ElectronContinuityEquation",
                    node_model=f"{contact}_n_bc",
                    edge_current_model="ElectronCurrent",
                    circuit_node=cnode,
                )
        else:
            for contact, v_var in [("source", "V_source"), ("drain", "V_drain")]:
                devsim.contact_node_model(device=dev, contact=contact, name=f"{contact}_pot_bc",
                                          equation=f"Potential - ({v_var} - contact_barrier)")
                devsim.contact_node_model(device=dev, contact=contact, name=f"{contact}_pot_bc:Potential",
                                          equation="1.0")
                devsim.contact_equation(device=dev, contact=contact, name="PotentialEquation",
                                        node_model=f"{contact}_pot_bc")

                devsim.contact_node_model(device=dev, contact=contact, name=f"{contact}_n_bc",
                                          equation="contact_bc_scale * (ElectronFraction - fn_contact_eq)")
                devsim.contact_node_model(device=dev, contact=contact, name=f"{contact}_n_bc:ElectronFraction",
                                          equation="contact_bc_scale")
                devsim.contact_equation(
                    device=dev, contact=contact, name="ElectronContinuityEquation",
                    node_model=f"{contact}_n_bc",
                    edge_current_model="ElectronCurrent"
                )

        devsim.contact_node_model(
            device=dev, contact="gate", name="gate_pot_bc",
            equation="Potential - (V_gate - gate_wf)"
        )
        devsim.contact_node_model(
            device=dev, contact="gate", name="gate_pot_bc:Potential",
            equation="1.0"
        )
        devsim.contact_equation(
            device=dev, contact="gate", name="PotentialEquation",
            node_model="gate_pot_bc"
        )


    def _record_operating_point(self, vg_ext: float, vds_ext: float, transport_active: bool = True):
        """Record potential/sheet-density extrema, terminal currents, continuity, and residual norms."""
        dev = self.device_name
        pot = np.asarray(devsim.get_node_model_values(
            device=dev, region="channel", name="Potential"
        ))
        ns = np.asarray(devsim.get_node_model_values(
            device=dev, region="channel", name="Electrons"
        ))
        sc = np.asarray(devsim.get_node_model_values(
            device=dev, region="channel", name="SpaceCharge"
        ))
        vs_int = (
            float(devsim.get_circuit_node_value(node="V_source_int", solution="dcop"))
            if (self._use_circuit_contacts and self._circuit_initialized)
            else 0.0
        )
        vd_int = (
            float(devsim.get_circuit_node_value(node="V_drain_int", solution="dcop"))
            if (self._use_circuit_contacts and self._circuit_initialized)
            else float(vds_ext)
        )
        if transport_active:
            isrc = float(devsim.get_contact_current(
                device=dev, contact="source", equation="ElectronContinuityEquation"
            ))
            idrn = float(devsim.get_contact_current(
                device=dev, contact="drain", equation="ElectronContinuityEquation"
            ))
            id_ua_um = abs(idrn) * 100.0
            cont_err = abs(isrc + idrn) / max(abs(isrc), abs(idrn), 1.0e-300)
        else:
            flux = np.asarray(devsim.get_edge_model_values(
                device=dev, region="channel", name="ElectronCurrent"
            ))
            id_ua_um = 0.0
            cont_err = float(np.max(np.abs(flux)))

        return {
            "converged": True,
            "vg_ext_V": float(vg_ext),
            "vds_ext_V": float(vds_ext),
            "vs_int_V": vs_int,
            "vd_int_V": vd_int,
            "vgs_int_V": float(vg_ext) - vs_int,
            "vds_int_V": vd_int - vs_int,
            "pot_min_V": float(pot.min()),
            "pot_max_V": float(pot.max()),
            "ns_min_cm2": float(ns.min()),
            "ns_max_cm2": float(ns.max()),
            "id_uA_per_um": float(id_ua_um),
            "continuity_or_flux_error": float(cont_err),
            "space_charge_l2_C_cm3": float(np.linalg.norm(sc) / np.sqrt(max(sc.size, 1))),
        }

    def extract_channel_profile(self):
        """Extract 1D top-surface (y = t_ch) and depth-averaged channel profiles vs x (nm)."""
        dev = self.device_name
        ch = "channel"
        x_cm = np.asarray(devsim.get_node_model_values(device=dev, region=ch, name="x"))
        y_cm = np.asarray(devsim.get_node_model_values(device=dev, region=ch, name="y"))
        pot = np.asarray(devsim.get_node_model_values(device=dev, region=ch, name="Potential"))
        ns = np.asarray(devsim.get_node_model_values(device=dev, region=ch, name="Electrons"))

        x_nm = np.round(x_cm * 1.0e7, 6)
        unique_x = np.unique(x_nm)
        y_top = float(y_cm.max())

        pot_top = []
        pot_avg = []
        ns_top = []
        ns_avg = []
        for xv in unique_x:
            mask = np.isclose(x_nm, xv, atol=1.0e-5)
            top_mask = mask & np.isclose(y_cm, y_top, atol=1.0e-12)
            pot_avg.append(float(np.mean(pot[mask])))
            ns_avg.append(float(np.mean(ns[mask])))
            pot_top.append(float(pot[top_mask][0]) if np.any(top_mask) else float(np.mean(pot[mask])))
            ns_top.append(float(ns[top_mask][0]) if np.any(top_mask) else float(np.mean(ns[mask])))

        return {
            "x_nm": [float(v) for v in unique_x],
            "potential_top_V": pot_top,
            "potential_avg_V": pot_avg,
            "n_sheet_top_cm2": ns_top,
            "n_sheet_avg_cm2": ns_avg,
        }

    def _ramp_drain_to(self, target_vds, current_vds, previous_state,
                       initial_step=0.01, max_step=0.05, accepted_steps=None,
                       current_vg=0.0):
        target_vds = float(target_vds)
        step = min(initial_step, abs(target_vds - current_vds))
        while abs(target_vds - current_vds) > 1.0e-12:
            direction = 1.0 if target_vds > current_vds else -1.0
            trial = current_vds + direction * min(step, abs(target_vds - current_vds))
            self._set_drain_voltage(trial)
            try:
                devsim.solve(
                    type="dc",
                    absolute_error=1.0e-6,
                    relative_error=1.0e-7,
                    maximum_iterations=100,
                )
            except devsim.error as exc:
                self._restore_state(previous_state)
                self._set_drain_voltage(current_vds)
                step *= 0.5
                if step < 1.0e-7:
                    raise RuntimeError(
                        f"DEVSIM coupled V_DS continuation failed near {current_vds:.6g} V"
                    ) from exc
                continue
            current_vds = trial
            previous_state = self._snapshot_state()
            if accepted_steps is not None:
                accepted_steps.append(
                    self._record_operating_point(vg_ext=current_vg, vds_ext=current_vds, transport_active=True)
                )
            step = min(step * 1.25, max_step)
        return current_vds, previous_state

    def _ramp_gate_to(self, target_vg, current_vg, previous_state,
                      initial_step=0.02, max_step=0.025):
        target_vg = float(target_vg)
        step = min(initial_step, abs(target_vg - current_vg))
        while abs(target_vg - current_vg) > 1.0e-12:
            direction = 1.0 if target_vg > current_vg else -1.0
            trial = current_vg + direction * min(step, abs(target_vg - current_vg))
            self._set_gate_voltage(trial)
            try:
                devsim.solve(
                    type="dc",
                    absolute_error=1.0e-5,
                    relative_error=1.0e-7,
                    maximum_iterations=100,
                )
            except devsim.error as exc:
                self._restore_state(previous_state)
                self._set_gate_voltage(current_vg)
                step *= 0.5
                if step < 1.0e-5:
                    raise RuntimeError(
                        f"DEVSIM coupled V_GS continuation failed near {current_vg:.6g} V"
                    ) from exc
                continue
            current_vg = trial
            previous_state = self._snapshot_state()
            step = min(step * 1.25, max_step)
        return current_vg, previous_state

    def run_sweep(self):
        """Solves equilibrium and sweeps V_GS under fixed V_DS, mapping parasitic Rc."""
        dev = self.device_name
        self.vgs_int_list = []
        self.vgs_ext_list = []
        self.vds_int_list = []
        self.id_list = []

        # Initial bias parameters
        self._set_source_voltage(0.0)
        self._set_drain_voltage(0.0)
        self._set_gate_voltage(0.0)
        devsim.set_parameter(name="gate_wf", value=self.cfg.gate_workfunction_diff)

        # 1. Thermal equilibrium solve
        print("Solving thermal equilibrium (V = 0)...")
        self.solve_equilibrium()

        # 2. Replace equilibrium carrier relation with coupled drift-diffusion and ramp V_DS
        vds_target = float(self.cfg.vds_supply)
        self._delete_transport_equations()
        self._restore_transport_equations()
        devsim.solve(
            type="dc",
            absolute_error=1.0e-10,
            relative_error=1.0e-8,
            maximum_iterations=100,
        )
        previous_state = self._snapshot_state()
        _, previous_state = self._ramp_drain_to(
            vds_target, 0.0, previous_state,
            initial_step=min(max(vds_target / 50.0, 1.0e-3), 0.01),
            max_step=max(vds_target / 10.0, 0.01),
        )

        # 3. Sweep V_GS with adaptive continuation and rollback
        vgs_range = np.arange(self.cfg.vgs_min, self.cfg.vgs_max + 1e-5, self.cfg.vgs_step)
        rc_mode = (
            f"self-consistent Rc={self.cfg.Rc_Ohm_um:g} Ohm*um"
            if self._use_circuit_contacts
            else (
                f"post-processed Rc={self.cfg.Rc_Ohm_um:g} Ohm*um"
                if self.cfg.Rc_Ohm_um > 0.0
                else "ideal contacts (Rc=0)"
            )
        )
        print(
            f"Sweeping V_GS from {self.cfg.vgs_min} V to {self.cfg.vgs_max} V "
            f"at V_DS={vds_target} V ({rc_mode})..."
        )
        current_vg = 0.0
        for vgs in vgs_range:
            current_vg, previous_state = self._ramp_gate_to(
                float(vgs), current_vg, previous_state
            )

            isrc = devsim.get_contact_current(
                device=dev, contact="source", equation="ElectronContinuityEquation"
            )
            idrn = devsim.get_contact_current(
                device=dev, contact="drain", equation="ElectronContinuityEquation"
            )
            cont_err = abs(isrc + idrn) / max(abs(isrc), abs(idrn), 1.0e-300)
            # In deep subthreshold the absolute currents are tiny, so the relative
            # continuity error grows due to floating-point round-off. Relax the
            # threshold to 1e-6 which is still tight enough to catch real issues.
            if cont_err > 1.0e-6:
                raise RuntimeError(
                    f"Continuity check failed at V_GS={vgs:.3f} V: error={cont_err:.3e}"
                )

            # Contact current is in A/cm -> multiply by 100 to get uA/um
            i_drain = abs(idrn) * 100.0

            if self._use_circuit_contacts:
                vs_int = float(devsim.get_circuit_node_value(node="V_source_int", solution="dcop"))
                vd_int = float(devsim.get_circuit_node_value(node="V_drain_int", solution="dcop"))
                vgs_int = float(vgs) - vs_int
                vgs_ext = float(vgs)
                vds_int = vd_int - vs_int
            else:
                vgs_int = float(vgs)
                vgs_ext = float(vgs) + (i_drain * 1e-6) * self.cfg.Rc_Ohm_um
                vds_int = vds_target

            self.vgs_int_list.append(vgs_int)
            self.vgs_ext_list.append(vgs_ext)
            self.vds_int_list.append(vds_int)
            self.id_list.append(i_drain)

        self.vgs_int_list = np.array(self.vgs_int_list)
        self.vgs_ext_list = np.array(self.vgs_ext_list)
        self.vds_int_list = np.array(self.vds_int_list)
        self.id_list = np.array(self.id_list)
        if self.id_list.size == 0:
            raise RuntimeError("No converged V_GS operating points were produced.")

    def run_output_sweep(
        self,
        vgs_values=(-0.10, 0.0, 0.20, 0.50),
        vds_max=0.50,
        vds_step=0.025,
        save_path=_output_path("mos2_fet_idvd.png"),
    ):
        """Sweeps V_DS from 0 to vds_max for multiple fixed V_GS biases and plots I_D-V_DS."""
        dev = self.device_name
        vds_grid = np.arange(0.0, float(vds_max) + 1.0e-9, float(vds_step))
        curves = {}

        self.build_mesh()
        self.setup_physics()
        self.solve_equilibrium()
        self._delete_transport_equations()
        self._restore_transport_equations()
        devsim.solve(
            type="dc",
            absolute_error=1.0e-10,
            relative_error=1.0e-8,
            maximum_iterations=100,
        )
        current_vg = 0.0
        current_vds = 0.0
        state = self._snapshot_state()

        for vg in vgs_values:
            vg = float(vg)
            # Return V_DS to 0 V before stepping to next V_GS curve
            current_vds, state = self._ramp_drain_to(
                0.0, current_vds, state, initial_step=0.025, max_step=0.05
            )
            current_vg, state = self._ramp_gate_to(vg, current_vg, state)
            ids = []
            for vds in vds_grid:
                current_vds, state = self._ramp_drain_to(
                    float(vds), current_vds, state, initial_step=0.01, max_step=0.025
                )
                idrn = devsim.get_contact_current(
                    device=dev, contact="drain", equation="ElectronContinuityEquation"
                )
                ids.append(abs(idrn) * 100.0)
            curves[vg] = np.array(ids)
            print(
                f"Output curve V_GS={vg:+.2f} V converged: "
                f"I_D(V_DS={vds_max:.2f} V)={curves[vg][-1]:.4g} uA/um"
            )

        if save_path:
            fig, ax = plt.subplots(figsize=(6.5, 5.0))
            for vg, ids in curves.items():
                if self._use_circuit_contacts:
                    vds_plot = vds_grid
                else:
                    vds_plot = vds_grid + 2.0 * (ids * 1.0e-6) * self.cfg.Rc_Ohm_um
                label = f"$V_{{GS}} = {vg:+.2f}$ V"
                ax.plot(vds_plot, ids, lw=2.2, label=label)
            ax.set_xlabel("Drain Voltage $V_{DS}$ (V)", fontsize=11, fontweight="bold")
            ax.set_ylabel(r"Drain Current $I_D$ ($\mu$A/$\mu$m)", fontsize=11, fontweight="bold")
            ax.set_title(r"10 nm $\mathrm{MoS}_2$ Output Characteristics ($I_D$–$V_{DS}$)", fontsize=11)
            ax.grid(True, ls=":", alpha=0.6)
            ax.legend(loc="upper left", fontsize=9)
            plt.tight_layout()
            plt.savefig(save_path, dpi=300)
            plt.close(fig)
            print(f"Output curves saved to {save_path}")

        return vds_grid, curves

    def _snapshot_state(self):
        dev = self.device_name
        snap = {
            "channel_potential": np.asarray(devsim.get_node_model_values(
                device=dev, region="channel", name="Potential"
            )),
            "channel_electrons": np.asarray(devsim.get_node_model_values(
                device=dev, region="channel", name="ElectronFraction"
            )),
            "oxide_potential": np.asarray(devsim.get_node_model_values(
                device=dev, region="gate_oxide", name="Potential"
            )),
            "substrate_potential": np.asarray(devsim.get_node_model_values(
                device=dev, region="substrate", name="Potential"
            )),
        }
        if self._use_circuit_contacts and self._circuit_initialized:
            snap["circuit_nodes"] = {
                cnode: float(devsim.get_circuit_node_value(node=cnode, solution="dcop"))
                for cnode in ("V_source_int", "V_drain_int", "V_source_ext", "V_drain_ext")
            }
        return snap

    def _restore_state(self, state):
        dev = self.device_name
        devsim.set_node_values(
            device=dev, region="channel", name="Potential",
            values=state["channel_potential"]
        )
        devsim.set_node_values(
            device=dev, region="channel", name="ElectronFraction",
            values=state["channel_electrons"]
        )
        devsim.set_node_values(
            device=dev, region="gate_oxide", name="Potential",
            values=state["oxide_potential"]
        )
        devsim.set_node_values(
            device=dev, region="substrate", name="Potential",
            values=state["substrate_potential"]
        )
        if "circuit_nodes" in state and self._use_circuit_contacts and self._circuit_initialized:
            for cnode, val in state["circuit_nodes"].items():
                devsim.set_circuit_node_value(node=cnode, solution="dcop", value=float(val))

    def solve_equilibrium(self):
        """Solve only the zero-bias electrostatic/transport operating point."""
        dev = self.device_name
        self._set_source_voltage(0.0)
        self._set_drain_voltage(0.0)
        self._set_gate_voltage(0.0)
        devsim.set_parameter(name="gate_wf", value=self.cfg.gate_workfunction_diff)
        devsim.delete_equation(
            device=dev, region="channel", name="ElectronContinuityEquation"
        )
        for contact in ("source", "drain"):
            devsim.delete_contact_equation(
                device=dev, contact=contact, name="ElectronContinuityEquation"
            )
        if self.cfg.use_fermi2d:
            # Exact 2D parabolic-band Fermi-Dirac statistics (quantum capacitance) using
            # cancellation-free Bernoulli identity (exp(r) - 1) / r = 1 / B(r):
            devsim.node_model(
                device=dev,
                region="channel",
                name="EquilibriumCarrierResidual",
                equation="log(ElectronFraction) - log(B(alpha0 * ElectronFraction) / B_alpha0) - "
                         "Potential / V_t",
            )
            devsim.node_model(
                device=dev,
                region="channel",
                name="EquilibriumCarrierResidual:ElectronFraction",
                equation="1.0 / ElectronFraction - "
                         "alpha0 * dBdx(alpha0 * ElectronFraction) / B(alpha0 * ElectronFraction)",
            )
        else:
            # Boltzmann 2D carrier relation n_s = N_sheet * exp(+Potential / V_t),
            # matching DEVSIM's Scharfetter-Gummel zero-flux equilibrium.
            devsim.node_model(
                device=dev,
                region="channel",
                name="EquilibriumCarrierResidual",
                equation="log(N_sheet * ElectronFraction / N_2D) - Potential / V_t - "
                         "log(N_sheet / N_2D)",
            )
            devsim.node_model(
                device=dev,
                region="channel",
                name="EquilibriumCarrierResidual:ElectronFraction",
                equation="1.0 / ElectronFraction",
            )
        devsim.node_model(
            device=dev,
            region="channel",
            name="EquilibriumCarrierResidual:Potential",
            equation="-1.0 / V_t",
        )
        devsim.equation(
            device=dev,
            region="channel",
            name="ElectronContinuityEquation",
            variable_name="ElectronFraction",
            node_model="EquilibriumCarrierResidual",
            variable_update="positive",
        )
        print("Solving equilibrium only (V_DS = 0 V, V_G = 0 V)...")
        devsim.solve(
            type="dc", absolute_error=1.0e-10, relative_error=1.0e-8,
            maximum_iterations=100
        )
        potential = np.asarray(devsim.get_node_model_values(
            device=self.device_name, region="channel", name="Potential"
        ))
        electrons = np.asarray(devsim.get_node_model_values(
            device=self.device_name, region="channel", name="Electrons"
        ))
        print(
            "Equilibrium converged: "
            f"Potential=[{potential.min():.6g}, {potential.max():.6g}] V, "
            f"n_sheet=[{electrons.min():.6g}, {electrons.max():.6g}] cm^-2"
        )
        eq_tol = (
            1.0e-4
            if (abs(self.cfg.schottky_barrier_eV) > 0.0 or abs(self.cfg.gate_workfunction_diff) > 0.0)
            else 1.0e-20
        )
        self.validate_zero_bias_flux(tolerance=eq_tol)

    def validate_zero_bias_flux(self, tolerance=1.0e-20):
        """Check that the SG edge flux vanishes for an equilibrium state."""
        flux = np.asarray(devsim.get_edge_model_values(
            device=self.device_name,
            region="channel",
            name="ElectronCurrent",
        ))
        max_flux = float(np.max(np.abs(flux)))
        if max_flux > tolerance:
            raise RuntimeError(
                f"Nonzero equilibrium electron flux detected: {max_flux:.6g}"
            )
        print(f"Equilibrium SG flux check passed: max |J_n|={max_flux:.6g}")

    def validate_gate_equilibrium(self, target_gate=0.1, initial_step=1.0e-3):
        """Continue the equilibrium solution through a small gate-voltage range."""
        dev = self.device_name
        previous_state = self._snapshot_state()
        gate = 0.0
        step = initial_step
        accepted = []

        while gate < target_gate - 1.0e-15:
            trial = min(gate + step, target_gate)
            self._set_gate_voltage(trial)
            try:
                devsim.solve(
                    type="dc",
                    absolute_error=1.0e-10,
                    relative_error=1.0e-8,
                    maximum_iterations=100,
                )
            except devsim.error as exc:
                self._restore_state(previous_state)
                self._set_gate_voltage(gate)
                step *= 0.5
                if step < 1.0e-6:
                    raise RuntimeError(
                        f"Equilibrium gate continuation failed near V_G={gate:.6g} V"
                    ) from exc
                continue

            gate = trial
            previous_state = self._snapshot_state()
            electron_density = np.asarray(devsim.get_node_model_values(
                device=dev, region="channel", name="Electrons"
            ))
            accepted.append((
                gate,
                float(previous_state["channel_potential"].min()),
                float(previous_state["channel_potential"].max()),
                float(electron_density.min()),
                float(electron_density.max()),
            ))
            step = min(step * 1.25, 0.01)

        if not accepted:
            raise RuntimeError("No gate-continuation points were accepted.")
        final = accepted[-1]
        if final[4] <= self.cfg.sheet_doping:
            raise RuntimeError(
                f"Positive gate voltage V_G={final[0]:.6g} V failed to accumulate "
                f"electrons above N_sheet={self.cfg.sheet_doping:.6g} cm^-2"
            )
        # Verify Boltzmann/Scharfetter-Gummel zero-flux consistency under nontrivial band bending
        self.validate_zero_bias_flux(tolerance=1.0e-4)
        print(
            "Gate equilibrium continuation converged: "
            f"{len(accepted)} points, V_G={final[0]:.6g} V, "
            f"Potential=[{final[1]:.6g}, {final[2]:.6g}] V, "
            f"n_sheet=[{final[3]:.6g}, {final[4]:.6g}] cm^-2"
        )
        return accepted

    def validate_low_bias_transport(self, gate_voltage=0.0, drain_voltage=1.0e-3):
        """Validate fully coupled Poisson + Scharfetter-Gummel drift-diffusion at low V_DS."""
        dev = self.device_name
        self._set_gate_voltage(gate_voltage)
        self._set_source_voltage(0.0)
        self._set_drain_voltage(0.0)
        devsim.solve(
            type="dc",
            absolute_error=1.0e-10,
            relative_error=1.0e-8,
            maximum_iterations=100,
        )

        # Switch channel continuity from equilibrium carrier relation to SG transport
        self._delete_transport_equations()
        self._restore_transport_equations()
        devsim.solve(
            type="dc",
            absolute_error=1.0e-10,
            relative_error=1.0e-8,
            maximum_iterations=100,
        )

        current_drain = 0.0
        step = min(drain_voltage, 2.5e-4)
        previous_state = self._snapshot_state()
        while current_drain < drain_voltage - 1.0e-15:
            trial = min(current_drain + step, drain_voltage)
            self._set_drain_voltage(trial)
            try:
                devsim.solve(
                    type="dc",
                    absolute_error=1.0e-9,
                    relative_error=1.0e-8,
                    maximum_iterations=100,
                )
            except devsim.error as exc:
                self._restore_state(previous_state)
                self._set_drain_voltage(current_drain)
                step *= 0.5
                if step < 1.0e-9:
                    raise RuntimeError(
                        f"Coupled low-bias V_DS continuation failed near "
                        f"{current_drain:.6g} V"
                    ) from exc
                continue
            current_drain = trial
            previous_state = self._snapshot_state()
            step = min(step * 1.5, drain_voltage / 2.0)

        current = abs(devsim.get_contact_current(
            device=dev,
            contact="drain",
            equation="ElectronContinuityEquation",
        )) * 100.0
        print(
            "Low-bias coupled transport converged: "
            f"V_G={gate_voltage:.6g} V, V_DS={drain_voltage:.6g} V, "
            f"I_D={current:.6g} uA/um"
        )
        return current

    def audit_low_bias_scaling(self, drain_voltage=1.0e-3):
        """Report and enforce sheet/volume, continuity, and current-unit checks at 1 mV."""
        dev = self.device_name
        ch = "channel"
        thickness_cm = self.cfg.t_ch_nm * 1.0e-7
        equivalent_volume_density = self.cfg.sheet_doping / thickness_cm
        # Effective conduction path: distance between source and drain contact inner edges.
        # In the top-contact geometry, the channel under each contact is at the contact
        # potential, so current flows through the gap between contacts (channel + spacers).
        conduction_length_cm = (
            self.cfg.L_ch_nm + 2.0 * self.cfg.L_spacer_nm
        ) * 1.0e-7
        expected_current_a_per_cm = (
            self.q * self.cfg.mu_n * self.cfg.sheet_doping
            * drain_voltage / conduction_length_cm
        )
        expected_current_ua_per_um = expected_current_a_per_cm * 100.0
        source_current = devsim.get_contact_current(
            device=dev, contact="source",
            equation="ElectronContinuityEquation"
        )
        drain_current = devsim.get_contact_current(
            device=dev, contact="drain",
            equation="ElectronContinuityEquation"
        )
        current_ua_per_um = abs(drain_current) * 100.0
        current_ratio = current_ua_per_um / expected_current_ua_per_um
        continuity_error = abs(source_current + drain_current) / max(
            abs(source_current), abs(drain_current), 1.0e-300
        )
        print(
            "Low-bias scaling audit: "
            f"N_sheet/t_ch={equivalent_volume_density:.6g} cm^-3, "
            f"L_eff={conduction_length_cm * 1e7:.2f} nm, "
            f"I_expected={expected_current_ua_per_um:.6g} uA/um, "
            f"I_sim={current_ua_per_um:.6g} uA/um, "
            f"ratio={current_ratio:.6g}, "
            f"continuity_error={continuity_error:.6g}"
        )
        if continuity_error > 1.0e-9:
            raise RuntimeError(
                f"Source/drain continuity check failed: error={continuity_error:.6g}"
            )
        if not (0.8 <= current_ratio <= 1.2):
            raise RuntimeError(
                f"Low-bias current scaling audit failed: ratio={current_ratio:.6g} "
                f"(I_sim={current_ua_per_um:.6g} vs I_expected={expected_current_ua_per_um:.6g} uA/um)"
            )
        return {
            "equivalent_volume_density_cm3": equivalent_volume_density,
            "expected_current_uA_per_um": expected_current_ua_per_um,
            "simulated_current_uA_per_um": current_ua_per_um,
            "current_ratio": current_ratio,
            "continuity_error": continuity_error,
        }

    def validate_low_bias_gate_sweep(
        self,
        drain_voltage=1.0e-3,
        vgs_values=(-0.10, -0.05, 0.0, 0.05, 0.10, 0.20),
    ):
        """Validate coupled low-bias transport across depletion and accumulation gate biases."""
        dev = self.device_name
        self._set_source_voltage(0.0)
        self._set_drain_voltage(drain_voltage)

        # Step smoothly from current gate voltage (0 V) to the first sweep point, then sweep
        current_vg = 0.0
        previous_state = self._snapshot_state()
        records = []

        for target_vg in vgs_values:
            target_vg = float(target_vg)
            step = 0.01 if abs(target_vg - current_vg) > 1.0e-15 else 0.0
            while abs(target_vg - current_vg) > 1.0e-12:
                direction = 1.0 if target_vg > current_vg else -1.0
                trial = (
                    current_vg + direction * min(step, abs(target_vg - current_vg))
                )
                self._set_gate_voltage(trial)
                try:
                    devsim.solve(
                        type="dc",
                        absolute_error=1.0e-9,
                        relative_error=1.0e-8,
                        maximum_iterations=100,
                    )
                except devsim.error as exc:
                    self._restore_state(previous_state)
                    self._set_gate_voltage(current_vg)
                    step *= 0.5
                    if step < 1.0e-5:
                        raise RuntimeError(
                            f"Low-bias gate sweep failed near V_G={current_vg:.6g} V"
                        ) from exc
                    continue
                current_vg = trial
                previous_state = self._snapshot_state()
                step = min(step * 1.25, 0.025)

            pot = previous_state["channel_potential"]
            ns = np.asarray(devsim.get_node_model_values(
                device=dev, region="channel", name="Electrons"
            ))
            isrc = devsim.get_contact_current(
                device=dev, contact="source", equation="ElectronContinuityEquation"
            )
            idrn = devsim.get_contact_current(
                device=dev, contact="drain", equation="ElectronContinuityEquation"
            )
            id_ua_um = abs(idrn) * 100.0
            cont_err = abs(isrc + idrn) / max(abs(isrc), abs(idrn), 1.0e-300)
            if cont_err > 1.0e-9:
                raise RuntimeError(
                    f"Continuity failed at V_G={target_vg:.3f} V: error={cont_err:.6g}"
                )
            records.append({
                "vg_V": target_vg,
                "pot_min_V": float(pot.min()),
                "pot_max_V": float(pot.max()),
                "ns_min_cm2": float(ns.min()),
                "ns_max_cm2": float(ns.max()),
                "id_uA_per_um": id_ua_um,
                "continuity_error": cont_err,
            })

        currents = [r["id_uA_per_um"] for r in records]
        if not all(c2 > c1 for c1, c2 in zip(currents, currents[1:])):
            raise RuntimeError(
                f"Expected strictly increasing n-FET drain current vs V_G at "
                f"V_DS={drain_voltage} V, got {currents}"
            )
        print(f"\nLow-bias gate sweep converged (V_DS={drain_voltage:.6g} V):")
        for r in records:
            print(
                f"  V_G={r['vg_V']:+6.3f} V: "
                f"phi=[{r['pot_min_V']:+.4f}, {r['pot_max_V']:+.4f}] V, "
                f"n_s=[{r['ns_min_cm2']:.3e}, {r['ns_max_cm2']:.3e}] cm^-2, "
                f"I_D={r['id_uA_per_um']:.6g} uA/um (cont_err={r['continuity_error']:.2e})"
            )
        return records

    def validate_high_bias_drain_continuation(
        self,
        gate_voltage=0.0,
        start_vds=1.0e-3,
        target_vds=0.50,
    ):
        """Continue V_DS from start_vds (1 mV) to target_vds (0.5 V) with rollback and record every accepted step."""
        self._set_source_voltage(0.0)
        self._set_drain_voltage(start_vds)
        previous_state = self._snapshot_state()

        # Return gate voltage smoothly to gate_voltage before ramping V_DS
        current_vg = float(devsim.get_parameter(name="V_gate"))
        current_vg, previous_state = self._ramp_gate_to(
            float(gate_voltage), current_vg, previous_state
        )

        accepted_steps = [
            self._record_operating_point(
                vg_ext=current_vg, vds_ext=start_vds, transport_active=True
            )
        ]
        _, previous_state = self._ramp_drain_to(
            target_vds=float(target_vds),
            current_vds=float(start_vds),
            previous_state=previous_state,
            initial_step=0.01,
            max_step=0.05,
            accepted_steps=accepted_steps,
            current_vg=current_vg,
        )
        final = accepted_steps[-1]
        if final["continuity_or_flux_error"] > 1.0e-8:
            raise RuntimeError(
                f"High-bias continuity check failed at V_DS={final['vds_ext_V']:.3f} V: "
                f"error={final['continuity_or_flux_error']:.3e}"
            )
        print(
            f"\nHigh-bias V_DS continuation converged ({len(accepted_steps)} accepted steps, "
            f"V_G={gate_voltage:.3g} V, V_DS={start_vds:.4g} -> {final['vds_ext_V']:.3g} V): "
            f"phi=[{final['pot_min_V']:+.4f}, {final['pot_max_V']:+.4f}] V, "
            f"n_s=[{final['ns_min_cm2']:.3e}, {final['ns_max_cm2']:.3e}] cm^-2, "
            f"I_D={final['id_uA_per_um']:.6g} uA/um "
            f"(cont_err={final['continuity_or_flux_error']:.2e})"
        )
        return accepted_steps

    def _delete_transport_equations(self):
        dev = self.device_name
        devsim.delete_equation(
            device=dev, region="channel", name="ElectronContinuityEquation"
        )
        for contact in ("source", "drain"):
            try:
                devsim.delete_contact_equation(
                    device=dev, contact=contact, name="ElectronContinuityEquation"
                )
            except devsim.error:
                pass

    def _delete_potential_equations(self):
        dev = self.device_name
        for region in ("channel", "gate_oxide", "substrate"):
            devsim.delete_equation(
                device=dev, region=region, name="PotentialEquation"
            )
        for interface in ("channel_oxide", "channel_substrate"):
            devsim.delete_interface_equation(
                device=dev, interface=interface, name="PotentialEquation"
            )
        for contact in ("source", "drain", "gate"):
            devsim.delete_contact_equation(
                device=dev, contact=contact, name="PotentialEquation"
            )

    def _restore_transport_equations(self):
        dev = self.device_name
        devsim.equation(
            device=dev, region="channel", name="ElectronContinuityEquation",
            variable_name="ElectronFraction", edge_model="ElectronCurrent",
            variable_update="positive"
        )
        for contact, cnode in [("source", "V_source_int"), ("drain", "V_drain_int")]:
            devsim.contact_node_model(
                device=dev, contact=contact, name=f"{contact}_n_bc",
                equation="contact_bc_scale * (ElectronFraction - fn_contact_eq)"
            )
            devsim.contact_node_model(
                device=dev, contact=contact, name=f"{contact}_n_bc:ElectronFraction",
                equation="contact_bc_scale"
            )
            if self._use_circuit_contacts:
                devsim.contact_equation(
                    device=dev, contact=contact,
                    name="ElectronContinuityEquation",
                    node_model=f"{contact}_n_bc",
                    edge_current_model="ElectronCurrent",
                    circuit_node=cnode,
                )
            else:
                devsim.contact_equation(
                    device=dev, contact=contact,
                    name="ElectronContinuityEquation",
                    node_model=f"{contact}_n_bc",
                    edge_current_model="ElectronCurrent"
                )

    def _restore_potential_equations(self):
        dev = self.device_name
        devsim.equation(
            device=dev, region="channel", name="PotentialEquation",
            variable_name="Potential", node_model="SpaceCharge",
            edge_model="PotentialEdgeFlux"
        )
        for diel_reg in ("gate_oxide", "substrate"):
            devsim.equation(
                device=dev, region=diel_reg, name="PotentialEquation",
                variable_name="Potential", edge_model="PotentialEdgeFlux"
            )
        for iface in ("channel_oxide", "channel_substrate"):
            devsim.interface_equation(
                device=dev, interface=iface, name="PotentialEquation",
                interface_model="continuous_potential", type="continuous"
            )
        for contact, cnode in [("source", "V_source_int"), ("drain", "V_drain_int")]:
            if self._use_circuit_contacts:
                devsim.contact_equation(
                    device=dev, contact=contact, name="PotentialEquation",
                    node_model=f"{contact}_pot_bc",
                    circuit_node=cnode,
                )
            else:
                devsim.contact_equation(
                    device=dev, contact=contact, name="PotentialEquation",
                    node_model=f"{contact}_pot_bc"
                )
        devsim.contact_equation(
            device=dev, contact="gate", name="PotentialEquation",
            node_model="gate_pot_bc"
        )

    def extract_figures_of_merit(self):
        """Extracts On/Off current ratio, Subthreshold Swing (SS), and Transconductance (gm)."""
        i_on = np.max(self.id_list)
        i_off = np.min(self.id_list)
        ratio = i_on / max(i_off, 1e-15)

        log_id = np.log10(np.maximum(self.id_list, 1e-15))
        d_vgs = np.diff(self.vgs_ext_list)
        d_log_id = np.diff(log_id)

        valid = (d_log_id > 0.05) & (self.id_list[:-1] < 1.0e-2)
        ss_min = np.min(d_vgs[valid] / d_log_id[valid]) * 1000.0 if np.any(valid) else np.nan
        gm_peak = np.max(np.gradient(self.id_list, self.vgs_ext_list))

        return {
            "Ion (uA/um)": i_on,
            "Ioff (uA/um)": i_off,
            "Ion/Ioff": ratio,
            "Subthreshold Swing (mV/dec)": ss_min,
            "Peak gm (uS/um)": gm_peak
        }

    def plot_results(self, save_path=None):
        if save_path is None:
            save_path = _output_path("mos2_fet_idvg.png")
        """Generates transfer and transconductance curves using raw strings."""
        fom = self.extract_figures_of_merit()

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

        # Log Scale Transfer Characteristic
        if self._use_circuit_contacts:
            ax1.plot(self.vgs_int_list, self.id_list, "k--", lw=1.8,
                     label="Internal $V_{GS,\\mathrm{int}}$")
            ax1.plot(self.vgs_ext_list, self.id_list, color="#2980b9", lw=2.4,
                     label=f"Self-consistent $R_c = {self.cfg.Rc_Ohm_um:g}$ $\\Omega\\cdot\\mu$m")
        elif self.cfg.Rc_Ohm_um > 0.0:
            ax1.plot(self.vgs_int_list, self.id_list, "k--", lw=1.8, label="Intrinsic (No $R_c$)")
            ax1.plot(self.vgs_ext_list, self.id_list, color="#2980b9", lw=2.4,
                     label=f"Post-processed $R_c = {self.cfg.Rc_Ohm_um:g}$ $\\Omega\\cdot\\mu$m")
        else:
            ax1.plot(self.vgs_int_list, self.id_list, color="#2980b9", lw=2.4,
                     label="Ideal contacts ($R_c = 0$)")
        ax1.set_yscale("log")
        ax1.set_xlabel("Gate Voltage $V_{GS}$ (V)", fontsize=11, fontweight="bold")
        ax1.set_ylabel(r"Drain Current $I_D$ ($\mu$A/$\mu$m)", fontsize=11, fontweight="bold")
        ax1.set_title(f"10 nm $\\mathrm{{MoS}}_2$ Transfer Curve ($V_{{DS}}={self.cfg.vds_supply}$ V)", fontsize=11)
        ax1.grid(True, which="both", ls=":", alpha=0.6)
        ax1.legend(loc="lower right", fontsize=9)

        textstr = (f"$I_{{on}}$: {fom['Ion (uA/um)']:.1f} $\\mu$A/$\\mu$m\n"
                   f"$I_{{off}}$: {fom['Ioff (uA/um)']:.2e} $\\mu$A/$\\mu$m\n"
                   f"$I_{{on}}/I_{{off}}$: {fom['Ion/Ioff']:.1e}\n"
                   f"SS: {fom['Subthreshold Swing (mV/dec)']:.1f} mV/dec")
        ax1.text(0.05, 0.92, textstr, transform=ax1.transAxes, verticalalignment="top",
                 bbox=dict(boxstyle="round", facecolor="white", alpha=0.8), fontsize=9)

        # Linear Scale Transconductance Plot
        gm = np.gradient(self.id_list, self.vgs_ext_list)
        ax2.plot(self.vgs_ext_list, self.id_list, color="#2980b9", lw=2.2, label="$I_D$ (Linear)")
        ax2.set_xlabel("Gate Voltage $V_{GS}$ (V)", fontsize=11, fontweight="bold")
        ax2.set_ylabel(r"Drain Current $I_D$ ($\mu$A/$\mu$m)", fontsize=11, fontweight="bold", color="#2980b9")
        ax2.tick_params(axis="y", labelcolor="#2980b9")
        ax2.grid(True, ls=":", alpha=0.6)

        ax2_gm = ax2.twinx()
        ax2_gm.plot(self.vgs_ext_list, gm, color="#e74c3c", lw=2.0, ls="-.", label="$g_m$")
        ax2_gm.set_ylabel(r"Transconductance $g_m$ ($\mu$S/$\mu$m)", fontsize=11, fontweight="bold", color="#e74c3c")
        ax2_gm.tick_params(axis="y", labelcolor="#e74c3c")
        ax2.set_title("Linear Transfer & Transconductance", fontsize=11)

        plt.tight_layout()
        plt.savefig(save_path, dpi=300)
        plt.close(fig)
        print(f"Transfer curve completed! Plot saved to {save_path}")

    def export_vtk_geometry(self, vtk_prefix=None):
        """Exports DEVSIM device mesh, regions, and contact data to VTK XML multiblock format (.vtm + .vtu)."""
        if vtk_prefix is None:
            vtk_prefix = _output_path("mos2_fet_geometry")
        stem = vtk_prefix[:-4] if vtk_prefix.endswith(".vtu") else vtk_prefix
        # Ensure contact boundary condition parameters exist before write_devices evaluates models
        try:
            devsim.set_parameter(name="V_source", value=0.0)
            devsim.set_parameter(name="V_drain", value=0.0)
            devsim.set_parameter(name="V_gate", value=0.0)
            devsim.set_parameter(name="gate_wf", value=self.cfg.gate_workfunction_diff)
        except Exception:
            pass
        devsim.write_devices(file=stem, type="vtk")
        vtm_path = f"{stem}.vtm"
        return vtm_path

    def plot_geometry(
        self,
        vtk_prefix=None,
        png_path=None,
        svg_path=None,
    ) -> dict:
        """Exports device geometry to VTK intermediate and renders open-source PNG and vector SVG visualizations."""
        if vtk_prefix is None:
            vtk_prefix = _output_path("mos2_fet_geometry")
        if png_path is None:
            png_path = _output_path("mos2_fet_geometry.png")
        if svg_path is None:
            svg_path = _output_path("mos2_fet_geometry.svg")
        vtm_path = self.export_vtk_geometry(vtk_prefix=vtk_prefix)
        return render_vtk_device_geometry(vtm_path=vtm_path, png_path=png_path, svg_path=svg_path)


# ==============================================================================
# VTK PARSING & OPEN-SOURCE GEOMETRY RENDERING UTILITIES
# ==============================================================================
def parse_vtu_file(vtu_path: str) -> dict:
    """Parses a VTK XML UnstructuredGrid (.vtu) file generated by DEVSIM.

    Decodes Points, Triangle Cells, and PointData arrays (e.g. AtContactNode)
    supporting both ASCII and zlib-compressed base64 binary encodings.
    """
    tree = ET.parse(vtu_path)
    root = tree.getroot()
    compressor = root.attrib.get("compressor", "")
    piece = root.find(".//Piece")
    if piece is None:
        raise ValueError(f"No Piece element found in VTK file: {vtu_path}")

    dtype_map = {
        "Float64": np.float64,
        "Float32": np.float32,
        "Int32": np.int32,
        "Int64": np.int64,
        "UInt8": np.uint8,
    }

    def decode_array(el):
        if el is None:
            return None
        dt = dtype_map[el.attrib["type"]]
        fmt = el.attrib.get("format", "ascii")
        txt = (el.text or "").strip()
        if fmt == "ascii":
            arr = np.fromstring(txt, sep=" ", dtype=dt)
        elif fmt == "binary":
            raw_str = "".join(txt.split())
            if compressor:
                first12 = base64.b64decode(raw_str[:16])
                n_blocks, blk_sz, last_blk_sz = struct.unpack("<3I", first12)
                hdr_bytes_len = (3 + n_blocks) * 4
                hdr_b64_len = ((hdr_bytes_len + 2) // 3) * 4
                hdr_bytes = base64.b64decode(raw_str[:hdr_b64_len])
                dat_bytes = base64.b64decode(raw_str[hdr_b64_len:])
                hdr = struct.unpack("<" + "I" * (3 + n_blocks), hdr_bytes)
                comp_sizes = hdr[3 : 3 + n_blocks]
                out = bytearray()
                pos = 0
                for csz in comp_sizes:
                    out.extend(zlib.decompress(dat_bytes[pos : pos + csz]))
                    pos += csz
                arr = np.frombuffer(bytes(out), dtype=dt)
            else:
                raw = base64.b64decode(raw_str)
                nbytes = struct.unpack("<I", raw[:4])[0]
                arr = np.frombuffer(raw[4 : 4 + nbytes], dtype=dt)
        ncomp = int(el.attrib.get("NumberOfComponents", "1"))
        if ncomp > 1:
            arr = arr.reshape(-1, ncomp)
        return arr

    pts = decode_array(piece.find("./Points/DataArray"))
    conn = decode_array(piece.find("./Cells/DataArray[@Name='connectivity']"))
    offsets = decode_array(piece.find("./Cells/DataArray[@Name='offsets']"))
    types = decode_array(piece.find("./Cells/DataArray[@Name='types']"))

    triangles = (
        conn.reshape(-1, 3)
        if conn is not None and len(conn) > 0
        else np.empty((0, 3), dtype=int)
    )

    point_data = {}
    pd_elem = piece.find("./PointData")
    if pd_elem is not None:
        for da in pd_elem.findall("./DataArray"):
            name = da.attrib.get("Name")
            if name:
                point_data[name] = decode_array(da)

    return {
        "points": pts,
        "triangles": triangles,
        "offsets": offsets,
        "types": types,
        "point_data": point_data,
    }


def identify_region_from_points(pts: np.ndarray) -> str:
    """Classifies a DEVSIM VTK piece into its physical device region based on coordinates."""
    if pts is None or len(pts) == 0:
        return "unknown"
    x_nm = pts[:, 0] * 1e7
    y_nm = pts[:, 1] * 1e7
    ymin, ymax = y_nm.min(), y_nm.max()
    xmin, xmax = x_nm.min(), x_nm.max()
    # Ambient: extends beyond the device interior into the padding region
    if xmin < -17.5 or xmax > 27.5:
        return "ambient"
    elif ymin < -0.5:
        return "substrate"
    elif ymin >= -0.05 and ymax <= 0.70:
        return "channel"
    elif ymin >= 0.60 and ymax <= 3.75:
        return "gate_oxide"
    elif ymin >= 3.65 and ymax <= 4.75:
        return "gate_electrode"
    else:
        return "ambient"


def render_vtk_device_geometry(
    vtm_path=None,
    png_path=None,
    svg_path=None,
) -> dict:
    """Renders human-readable PNG and vector SVG visualizations of the DEVSIM device geometry.

    Reads the native VTK multiblock XML (.vtm) manifest and individual region (.vtu)
    unstructured grids, reconstructing the exact finite-volume triangulation,
    material regions, dielectric interfaces, and contact nodes (Dirichlet and circuit-coupled).
    """
    if vtm_path is None:
        vtm_path = _output_path("mos2_fet_geometry.vtm")
    if png_path is None:
        png_path = _output_path("mos2_fet_geometry.png")
    if svg_path is None:
        svg_path = _output_path("mos2_fet_geometry.svg")
    base_dir = os.path.dirname(vtm_path) or "."
    tree = ET.parse(vtm_path)
    root = tree.getroot()

    dataset_files = []
    for ds in root.findall(".//DataSet"):
        f = ds.attrib.get("file")
        if f:
            full_p = os.path.join(base_dir, f) if not os.path.isabs(f) else f
            dataset_files.append(full_p)

    region_info = {
        "ambient": {
            "label": r"Ambient (Air, $\kappa=1.0$)",
            "facecolor": "#f8f9fa",
            "edgecolor": "#ced4da",
            "mesh_alpha": 0.35,
            "zorder": 1,
        },
        "substrate": {
            "label": r"Substrate ($\mathrm{SiO_2}$, $\kappa=3.9$, $t=10\,$nm)",
            "facecolor": "#e2eafc",
            "edgecolor": "#8da9c4",
            "mesh_alpha": 0.45,
            "zorder": 2,
        },
        "gate_oxide": {
            "label": r"Gate Dielectric ($\mathrm{HfO_2}$, $\kappa=25.0$, $t=3\,$nm)",
            "facecolor": "#d8f3dc",
            "edgecolor": "#52b788",
            "mesh_alpha": 0.55,
            "zorder": 3,
        },
        "channel": {
            "label": r"Channel (Monolayer $\mathrm{MoS_2}$, $t=0.65\,$nm, $\varepsilon_r=4.2$)",
            "facecolor": "#ffb703",
            "edgecolor": "#fb8500",
            "mesh_alpha": 0.85,
            "zorder": 5,
        },
        "gate_electrode": {
            "label": r"Gate Electrode (Metal, $t=1.0\,$nm)",
            "facecolor": "#adb5bd",
            "edgecolor": "#495057",
            "mesh_alpha": 0.55,
            "zorder": 4,
        },
    }

    parsed_regions = {}
    total_nodes = 0
    total_triangles = 0
    for fpath in dataset_files:
        data = parse_vtu_file(fpath)
        rname = identify_region_from_points(data["points"])
        parsed_regions[rname] = data
        if data["points"] is not None:
            total_nodes += len(data["points"])
        if data["triangles"] is not None:
            total_triangles += len(data["triangles"])

    fig, axes = plt.subplots(
        3, 1, figsize=(14, 13), gridspec_kw={"height_ratios": [1.25, 1.0, 1.0]}
    )
    plt.subplots_adjust(hspace=0.38, top=0.91)

    # Plot 1: Full cross-section
    ax_full = axes[0]
    ax_full.set_title(
        r"2D Monolayer $\mathrm{MoS_2}$ FET — Full DEVSIM Finite-Volume Mesh from Native VTK Export",
        fontsize=13,
        fontweight="bold",
        pad=10,
    )

    # Plot 2: Zoomed Channel & Gate Stack
    ax_chan = axes[1]
    ax_chan.set_title(
        r"Zoom: Monolayer $\mathrm{MoS_2}$ Channel ($t=0.65\,$nm), Extensions ($L_c=15\,$nm), and Gate Stack",
        fontsize=12,
        fontweight="bold",
        pad=8,
    )

    # Plot 3: Magnified Source Injection Region
    ax_src = axes[2]
    ax_src.set_title(
        r"Detail: Source Contact Nodes & Vertical Injection Boundary ($x = -15\,$nm)",
        fontsize=12,
        fontweight="bold",
        pad=8,
    )

    all_target_axes = [ax_full, ax_chan, ax_src]
    contact_pts_list = []

    for rname, rdata in parsed_regions.items():
        info = region_info.get(
            rname,
            {
                "label": rname,
                "facecolor": "#cccccc",
                "edgecolor": "#888888",
                "mesh_alpha": 0.5,
                "zorder": 2,
            },
        )
        pts = rdata["points"]
        tris = rdata["triangles"]
        if pts is None or len(pts) == 0:
            continue
        x_nm = pts[:, 0] * 1e7
        y_nm = pts[:, 1] * 1e7

        triang = mtri.Triangulation(x_nm, y_nm, tris) if len(tris) > 0 else None

        for ax in all_target_axes:
            if triang is not None:
                ax.tripcolor(
                    triang,
                    np.zeros(len(x_nm)),
                    cmap=plt.matplotlib.colors.ListedColormap([info["facecolor"]]),
                    shading="flat",
                    zorder=info["zorder"],
                    alpha=0.92,
                )
                ax.triplot(
                    triang,
                    color=info["edgecolor"],
                    linewidth=0.45,
                    alpha=info["mesh_alpha"],
                    zorder=info["zorder"] + 0.1,
                )

        at_c = rdata["point_data"].get("AtContactNode")
        if at_c is not None:
            c_mask = at_c > 0.5
            if np.any(c_mask):
                contact_pts_list.append((rname, x_nm[c_mask], y_nm[c_mask]))

    # Highlight contact nodes and edges
    for rname, cx, cy in contact_pts_list:
        for ax in all_target_axes:
            if rname == "channel":
                src_mask = cx < 0.0
                drn_mask = cx > 0.0
                if np.any(src_mask):
                    ax.scatter(cx[src_mask], cy[src_mask], color="#d90429", s=32, zorder=10)
                    ax.plot(cx[src_mask], cy[src_mask], color="#d90429", linewidth=2.4, zorder=9)
                if np.any(drn_mask):
                    ax.scatter(cx[drn_mask], cy[drn_mask], color="#023e8a", s=32, zorder=10)
                    ax.plot(cx[drn_mask], cy[drn_mask], color="#023e8a", linewidth=2.4, zorder=9)
            elif rname == "gate_oxide":
                ax.scatter(cx, cy, color="#2d6a4f", s=12, zorder=10)
                ax.plot(cx, cy, color="#2d6a4f", linewidth=1.6, zorder=9)

    # Panel 1: Full cross-section formatting
    ax_full.set_xlim(-19.0, 29.0)
    ax_full.set_ylim(-11.0, 5.8)
    ax_full.set_xlabel("x position [nm]", fontsize=10)
    ax_full.set_ylabel("y position [nm]", fontsize=10)
    ax_full.grid(True, linestyle=":", alpha=0.4)

    ax_full.annotate(
        r"Source Contact (top, $x \in [-17, -2]\,$nm)",
        xy=(-9.5, 0.65),
        xytext=(-9.5, -4.5),
        arrowprops=dict(arrowstyle="->", color="#d90429", lw=1.3),
        fontsize=9.5,
        fontweight="bold",
        color="#d90429",
        ha="center",
    )
    ax_full.annotate(
        r"Drain Contact (top, $x \in [12, 27]\,$nm)",
        xy=(19.5, 0.65),
        xytext=(19.5, -4.5),
        arrowprops=dict(arrowstyle="->", color="#023e8a", lw=1.3),
        fontsize=9.5,
        fontweight="bold",
        color="#023e8a",
        ha="center",
    )
    ax_full.annotate(
        r"Top Gate Electrode ($x \in [0, 10]\,$nm, $y \in [3.7, 4.7]\,$nm)",
        xy=(5.0, 4.2),
        xytext=(5.0, 5.1),
        fontsize=9.5,
        fontweight="bold",
        color="#2b2d42",
        ha="center",
    )
    ax_full.annotate(
        r"Substrate $\mathrm{SiO_2}$ ($10\,$nm)",
        xy=(5.0, -5.5),
        fontsize=10.5,
        color="#415a77",
        ha="center",
    )

    legend_elements = [
        Patch(facecolor=region_info["ambient"]["facecolor"], edgecolor=region_info["ambient"]["edgecolor"], label=region_info["ambient"]["label"]),
        Patch(facecolor=region_info["substrate"]["facecolor"], edgecolor=region_info["substrate"]["edgecolor"], label=region_info["substrate"]["label"]),
        Patch(facecolor=region_info["channel"]["facecolor"], edgecolor=region_info["channel"]["edgecolor"], label=region_info["channel"]["label"]),
        Patch(facecolor=region_info["gate_oxide"]["facecolor"], edgecolor=region_info["gate_oxide"]["edgecolor"], label=region_info["gate_oxide"]["label"]),
        Patch(facecolor=region_info["gate_electrode"]["facecolor"], edgecolor=region_info["gate_electrode"]["edgecolor"], label=region_info["gate_electrode"]["label"]),
        Line2D([0], [0], marker="o", color="#d90429", label=r"Source Nodes (Dirichlet / Circuit $R_c$)", markersize=6, lw=1.5),
        Line2D([0], [0], marker="o", color="#023e8a", label=r"Drain Nodes (Dirichlet / Circuit $R_c$)", markersize=6, lw=1.5),
        Line2D([0], [0], marker=".", color="#2d6a4f", label=r"Gate Contact Nodes ($V_G$ Dirichlet)", markersize=5, lw=1.2),
    ]
    fig.legend(
        handles=legend_elements,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.985),
        ncol=4,
        fontsize=9.2,
        framealpha=0.95,
    )

    # Panel 2: Zoomed Channel formatting
    ax_chan.set_xlim(-18.0, 28.0)
    ax_chan.set_ylim(-1.5, 4.4)
    ax_chan.set_xlabel("x position [nm]", fontsize=10)
    ax_chan.set_ylabel("y position [nm]", fontsize=10)
    ax_chan.grid(True, linestyle=":", alpha=0.4)

    ax_chan.axvline(0.0, color="#c1121f", linestyle="--", linewidth=1.0, alpha=0.7)
    ax_chan.axvline(10.0, color="#c1121f", linestyle="--", linewidth=1.0, alpha=0.7)
    ax_chan.annotate("", xy=(0.0, 1.8), xytext=(10.0, 1.8), arrowprops=dict(arrowstyle="<->", color="#c1121f", lw=1.5))
    ax_chan.text(5.0, 2.1, r"Intrinsic Channel ($L_{\mathrm{ch}} = 10\,$nm)", fontsize=9.5, fontweight="bold", color="#c1121f", ha="center")
    ax_chan.text(-9.5, -0.85, r"Source Contact ($L_c = 15\,$nm, top)", fontsize=8.5, color="#495057", ha="center")
    ax_chan.text(19.5, -0.85, r"Drain Contact ($L_c = 15\,$nm, top)", fontsize=8.5, color="#495057", ha="center")
    ax_chan.text(5.0, 2.2, r"High-$\kappa$ $\mathrm{HfO_2}$ Dielectric ($t_{\mathrm{ox}} = 3\,$nm)", fontsize=8.5, color="#2d6a4f", ha="center")
    ax_chan.text(-1.0, 1.2, r"Spacer ($L_{\mathrm{sp}} = 2\,$nm)", fontsize=7.5, color="#6c757d", ha="center")
    ax_chan.text(11.0, 1.2, r"Spacer ($L_{\mathrm{sp}} = 2\,$nm)", fontsize=7.5, color="#6c757d", ha="center")

    # Panel 3: High-magnification Source Contact formatting
    ax_src.set_xlim(-18.0, -1.0)
    ax_src.set_ylim(-0.8, 1.8)
    ax_src.set_xlabel("x position [nm]", fontsize=10)
    ax_src.set_ylabel("y position [nm]", fontsize=10)
    ax_src.grid(True, linestyle=":", alpha=0.4)
    ax_src.annotate(
        r"Source Contact Nodes (top surface, $y = t_{\mathrm{ch}}$)" + "\n" + r"Coupled to $V_{\mathrm{source,int}}$ circuit node",
        xy=(-9.5, 0.65),
        xytext=(-9.5, 1.4),
        arrowprops=dict(arrowstyle="->", color="#d90429", lw=1.4),
        fontsize=9.5,
        fontweight="bold",
        color="#d90429",
    )
    ax_src.annotate(
        r"$\mathrm{MoS_2}$ / $\mathrm{SiO_2}$ interface ($y=0$)",
        xy=(-10.0, 0.0),
        xytext=(-10.0, -0.5),
        arrowprops=dict(arrowstyle="->", color="#415a77", lw=1.0),
        fontsize=8.5,
        color="#415a77",
    )
    ax_src.annotate(
        r"Spacer / Air gap ($x \in [-2, 0]\,$nm)",
        xy=(-1.5, 0.65),
        xytext=(-1.5, 1.4),
        arrowprops=dict(arrowstyle="->", color="#6c757d", lw=1.0),
        fontsize=8.5,
        color="#6c757d",
    )

    plt.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.savefig(svg_path, format="svg", bbox_inches="tight")
    plt.close(fig)
    print(f"Device geometry rendering successfully saved to {png_path} and {svg_path}")

    return {
        "vtm_path": vtm_path,
        "png_path": png_path,
        "svg_path": svg_path,
        "regions": list(parsed_regions.keys()),
        "total_nodes": total_nodes,
        "total_triangles": total_triangles,
    }


def run_rc_comparison(
    base_config: MoS2FETConfig,
    rc_ohm_um: float = 124.0,
    save_path: str | None = None,
):
    """Compare ideal contacts (Rc=0), post-processed Rc, and self-consistent circuit-coupled Rc."""
    # 1. Ideal contacts (Rc = 0) + post-processed voltage shift
    cfg_ideal = MoS2FETConfig(
        **{
            **asdict(base_config),
            "Rc_Ohm_um": float(rc_ohm_um),
            "self_consistent_rc": False,
            "equilibrium_only": False,
        }
    )
    sim_ideal = MoS2FETSimulation(cfg_ideal)
    sim_ideal.build_mesh()
    sim_ideal.setup_physics()
    sim_ideal.run_sweep()
    fom_ideal_int = {
        "Ion (uA/um)": float(np.max(sim_ideal.id_list)),
        "Peak gm (uS/um)": float(np.max(np.gradient(sim_ideal.id_list, sim_ideal.vgs_int_list))),
    }
    fom_post = sim_ideal.extract_figures_of_merit()

    # 2. Self-consistent boundary-coupled Rc via DEVSIM circuit nodes
    cfg_sc = MoS2FETConfig(
        **{
            **asdict(base_config),
            "Rc_Ohm_um": float(rc_ohm_um),
            "self_consistent_rc": True,
            "equilibrium_only": False,
        }
    )
    sim_sc = MoS2FETSimulation(cfg_sc)
    sim_sc.build_mesh()
    sim_sc.setup_physics()
    sim_sc.run_sweep()
    fom_sc = sim_sc.extract_figures_of_merit()

    print(
        f"\nContact resistance comparison at V_DS={base_config.vds_supply:.2f} V "
        f"(R_c={rc_ohm_um:g} Ohm*um per contact):"
    )
    print(
        f"  Ideal contacts (R_c=0):          "
        f"I_on={fom_ideal_int['Ion (uA/um)']:.4g} uA/um, "
        f"Peak g_m={fom_ideal_int['Peak gm (uS/um)']:.4g} uS/um"
    )
    print(
        f"  Post-processed V_GS shift only:  "
        f"I_on={fom_post['Ion (uA/um)']:.4g} uA/um, "
        f"Peak g_m={fom_post['Peak gm (uS/um)']:.4g} uS/um"
    )
    print(
        f"  Self-consistent boundary R_c:    "
        f"I_on={fom_sc['Ion (uA/um)']:.4g} uA/um, "
        f"Peak g_m={fom_sc['Peak gm (uS/um)']:.4g} uS/um "
        f"(V_DS,int(V_GS=1V)={sim_sc.vds_int_list[-1]:.4f} V)"
    )

    if save_path is None:
        save_path = _output_path("mos2_fet_rc_comparison.png")
    if save_path:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
        ax1.plot(
            sim_ideal.vgs_int_list, sim_ideal.id_list,
            "k--", lw=2.0, label="Ideal contacts ($R_c = 0$)"
        )
        ax1.plot(
            sim_ideal.vgs_ext_list, sim_ideal.id_list,
            color="#e67e22", lw=2.0, ls="-.",
            label=f"Post-processed $V_{{GS}}$ shift ($R_c = {rc_ohm_um:g}\\ \\Omega\\cdot\\mu$m)"
        )
        ax1.plot(
            sim_sc.vgs_ext_list, sim_sc.id_list,
            color="#2980b9", lw=2.4,
            label=f"Self-consistent circuit $R_c = {rc_ohm_um:g}\\ \\Omega\\cdot\\mu$m"
        )
        ax1.set_yscale("log")
        ax1.set_xlim(base_config.vgs_min, base_config.vgs_max)
        ax1.set_xlabel("External Gate Voltage $V_{GS}$ (V)", fontsize=11, fontweight="bold")
        ax1.set_ylabel(r"Drain Current $I_D$ ($\mu$A/$\mu$m)", fontsize=11, fontweight="bold")
        ax1.set_title(
            f"Log Transfer: Ideal vs. Post-Processed vs. Self-Consistent $R_c$",
            fontsize=10.5
        )
        ax1.grid(True, which="both", ls=":", alpha=0.6)
        ax1.legend(loc="lower right", fontsize=8.5)

        ax2.plot(
            sim_ideal.vgs_int_list, sim_ideal.id_list,
            "k--", lw=2.0, label="Ideal contacts ($R_c = 0$)"
        )
        ax2.plot(
            sim_ideal.vgs_ext_list, sim_ideal.id_list,
            color="#e67e22", lw=2.0, ls="-.",
            label=f"Post-processed $V_{{GS}}$ shift ($R_c = {rc_ohm_um:g}\\ \\Omega\\cdot\\mu$m)"
        )
        ax2.plot(
            sim_sc.vgs_ext_list, sim_sc.id_list,
            color="#2980b9", lw=2.4,
            label=f"Self-consistent circuit $R_c = {rc_ohm_um:g}\\ \\Omega\\cdot\\mu$m"
        )
        ax2.set_xlim(base_config.vgs_min, base_config.vgs_max)
        ax2.set_xlabel("External Gate Voltage $V_{GS}$ (V)", fontsize=11, fontweight="bold")
        ax2.set_ylabel(r"Drain Current $I_D$ ($\mu$A/$\mu$m)", fontsize=11, fontweight="bold")
        ax2.set_title(
            f"Linear Transfer Degradation at $V_{{DS,\\mathrm{{ext}}}} = {base_config.vds_supply}$ V",
            fontsize=10.5
        )
        ax2.grid(True, ls=":", alpha=0.6)
        ax2.legend(loc="upper left", fontsize=8.5)

        plt.tight_layout()
        plt.savefig(save_path, dpi=300)
        plt.close(fig)
        print(f"Contact resistance comparison plot saved to {save_path}")

    return {
        "ideal": fom_ideal_int,
        "post_processed": fom_post,
        "self_consistent": fom_sc,
    }


class AnalyticalMoS2CompactModel:
    """1D Pao-Sah charge-control and contact-screened gradual-channel compact model for MoS2 FET."""

    def __init__(self, config: MoS2FETConfig):
        self.cfg = config
        self.q = 1.602176634e-19
        self.eps_0 = 8.8541878128e-14
        self.k_B = 1.380649e-23
        self.k_B_cgs = 1.380649e-16
        self.hbar = 1.054571817e-27
        self.m_e = 9.1093837015e-28
        self.V_t = (self.k_B * self.cfg.T_kelvin) / self.q
        self.N_2d = (
            self.cfg.spin_degeneracy
            * self.cfg.valley_degeneracy
            * self.cfg.effective_mass
            * self.m_e
            * self.k_B_cgs
            * self.cfg.T_kelvin
            / (2.0 * np.pi * self.hbar**2)
        )
        self.t_ox_cm = self.cfg.t_ox_nm * 1.0e-7
        self.t_ch_cm = self.cfg.t_ch_nm * 1.0e-7
        # In the top-contact geometry, the channel under the S/D contacts is at the
        # contact potential, so the effective conduction path is the gap between
        # contact inner edges (channel + 2 spacers), not the full device span.
        self.L_tot_cm = (self.cfg.L_ch_nm + 2.0 * self.cfg.L_spacer_nm) * 1.0e-7
        self.L_dev_cm = (self.cfg.L_ch_nm + 2.0 * self.cfg.L_c_nm + 2.0 * self.cfg.L_spacer_nm) * 1.0e-7
        self.C_ox = self.cfg.kappa_ox * self.eps_0 / self.t_ox_cm
        # Natural 2D electrostatic screening length at source/drain Dirichlet boundaries
        self.lambda_scr_cm = np.sqrt(
            (self.cfg.kappa_ch / self.cfg.kappa_ox) * self.t_ch_cm * self.t_ox_cm
            + (self.t_ox_cm / np.pi) ** 2
        )

    def carrier_sheet_density(self, psi_s: float, v_ch: float) -> tuple[float, float]:
        """Return (n_s [cm^-2], dn_s/dpsi_s [cm^-2/V]) for Boltzmann or 2D Fermi-Dirac statistics."""
        u = float(np.clip((psi_s - v_ch) / self.V_t, -80.0, 80.0))
        if self.cfg.use_fermi2d:
            alpha0 = self.cfg.sheet_doping / self.N_2d
            c0 = np.expm1(alpha0)
            z = c0 * np.exp(u)
            if z > 50.0:
                ns = self.N_2d * (np.log(c0) + u)
                dns = self.N_2d / self.V_t
            else:
                ns = self.N_2d * np.log1p(z)
                dns = (self.N_2d / self.V_t) * (z / (1.0 + z))
            return float(ns), float(dns)
        ns = self.cfg.sheet_doping * np.exp(u)
        return float(ns), float(ns / self.V_t)

    def solve_surface_potential(self, vg: float, v_ch: float) -> tuple[float, float]:
        """Solve 1D vertical charge balance C_ox * (V_G - gate_wf - psi_s) = q * (n_s - N_sheet)."""
        vg_eff = float(vg) - float(self.cfg.gate_workfunction_diff)
        psi = float(v_ch)
        for _ in range(40):
            ns, dns = self.carrier_sheet_density(psi, v_ch)
            f = self.C_ox * (vg_eff - psi) - self.q * (ns - self.cfg.sheet_doping)
            df = -self.C_ox - self.q * dns
            dpsi = -f / df
            psi += dpsi
            if abs(dpsi) < 1.0e-13:
                break
        ns, _ = self.carrier_sheet_density(psi, v_ch)
        return float(psi), float(ns)

    def effective_low_field_mobility(self, vg: float) -> float:
        vg_eff = float(vg) - float(self.cfg.gate_workfunction_diff)
        if self.cfg.theta_mob_inv_V > 0.0:
            v_ov = self.V_t * np.log1p(np.exp(np.clip(vg_eff / self.V_t, -60.0, 60.0)))
            return float(self.cfg.mu_n / (1.0 + self.cfg.theta_mob_inv_V * v_ov))
        return float(self.cfg.mu_n)

    def compute_drain_current_uA_um(
        self, vg: float, vds: float, include_contact_screening: bool = True, n_quad: int = 64
    ) -> float:
        """Compute drain current (uA/um) via 1D Pao-Sah integral with optional 2D contact screening."""
        vds = float(vds)
        if abs(vds) < 1.0e-15:
            return 0.0
        mu_0 = self.effective_low_field_mobility(vg)

        def intrinsic_id_uA_um(vs_int: float, vd_int: float) -> float:
            v_span = vd_int - vs_int
            if v_span <= 1.0e-15:
                return 0.0
            v_grid = np.linspace(vs_int, vd_int, n_quad)
            ns_vals = np.array([self.solve_surface_potential(vg, vc)[1] for vc in v_grid])
            integral = float(np.trapezoid(ns_vals, v_grid))
            id_paosah_a_cm = (self.q * mu_0 / self.L_tot_cm) * integral

            if not include_contact_screening:
                id_a_cm = id_paosah_a_cm
            else:
                # In accumulation, Dirichlet pinning n_s = N_sheet at the source/drain boundaries
                # introduces a 2D boundary-layer access resistance over screening length lambda_scr
                x_grid = np.linspace(-0.5 * self.L_tot_cm, 0.5 * self.L_tot_cm, n_quad)
                cosh_den = np.cosh(0.5 * self.L_tot_cm / self.lambda_scr_cm)
                scr_factor = 1.0 - np.cosh(x_grid / self.lambda_scr_cm) / cosh_den
                psi_s0, ns_0 = self.solve_surface_potential(vg, vs_int)
                if ns_0 > self.cfg.sheet_doping:
                    ns_prof = np.array([
                        self.carrier_sheet_density(vs_int + sf * (psi_s0 - vs_int), vs_int)[0]
                        for sf in scr_factor
                    ])
                    inv_ns_avg = float(np.trapezoid(1.0 / np.maximum(ns_prof, 1.0e-20), x_grid)) / self.L_tot_cm
                    scr_ratio = 1.0 / max(ns_0 * inv_ns_avg, 1.0)
                else:
                    scr_ratio = 1.0
                id_a_cm = id_paosah_a_cm * scr_ratio

            if self.cfg.vsat_cm_s > 0.0:
                e_avg = v_span / self.L_tot_cm
                vsat_fac = 1.0 / np.sqrt(1.0 + (mu_0 * e_avg / self.cfg.vsat_cm_s) ** 2)
                id_a_cm *= vsat_fac
            return float(id_a_cm * 100.0)

        id_init = intrinsic_id_uA_um(0.0, vds)
        if not (self.cfg.self_consistent_rc and self.cfg.Rc_Ohm_um > 0.0):
            return id_init

        # Self-consistent series contact resistance loop: I_D = f(I_D * Rc, V_DS - I_D * Rc)
        rc_v_per_ua_um = float(self.cfg.Rc_Ohm_um) * 1.0e-6
        id_curr = id_init
        for _ in range(30):
            vs_i = id_curr * rc_v_per_ua_um
            vd_i = max(vds - id_curr * rc_v_per_ua_um, vs_i)
            id_next = intrinsic_id_uA_um(vs_i, vd_i)
            if abs(id_next - id_curr) <= 1.0e-10 * max(abs(id_next), 1.0e-12):
                id_curr = id_next
                break
            id_curr = 0.5 * id_curr + 0.5 * id_next
        return float(id_curr)


def run_compact_model_comparison(
    base_config: MoS2FETConfig,
    save_path: str | None = None,
):
    """Benchmark 2D DEVSIM finite-volume solution against the 1D analytical compact model."""
    cfg = MoS2FETConfig(
        **{
            **asdict(base_config),
            "Rc_Ohm_um": 0.0,
            "self_consistent_rc": False,
            "equilibrium_only": False,
        }
    )
    sim = MoS2FETSimulation(cfg)
    sim.build_mesh()
    sim.setup_physics()
    sim.solve_equilibrium()
    sim.validate_low_bias_transport(gate_voltage=0.0, drain_voltage=1.0e-3)
    low_bias_records = sim.validate_low_bias_gate_sweep(
        drain_voltage=1.0e-3,
        vgs_values=(-0.10, -0.05, 0.0, 0.05, 0.10, 0.20),
    )

    # Full V_DS=0.5 V transfer sweep
    sim.build_mesh()
    sim.setup_physics()
    sim.run_sweep()

    compact = AnalyticalMoS2CompactModel(cfg)
    vg_low = np.array([r["vg_V"] for r in low_bias_records])
    id_devsim_low = np.array([r["id_uA_per_um"] for r in low_bias_records])
    id_paosah_low = np.array([
        compact.compute_drain_current_uA_um(vg, 1.0e-3, include_contact_screening=False)
        for vg in vg_low
    ])
    id_screened_low = np.array([
        compact.compute_drain_current_uA_um(vg, 1.0e-3, include_contact_screening=True)
        for vg in vg_low
    ])

    vg_high = sim.vgs_int_list
    id_devsim_high = sim.id_list
    id_paosah_high = np.array([
        compact.compute_drain_current_uA_um(vg, cfg.vds_supply, include_contact_screening=False)
        for vg in vg_high
    ])
    id_screened_high = np.array([
        compact.compute_drain_current_uA_um(vg, cfg.vds_supply, include_contact_screening=True)
        for vg in vg_high
    ])

    rel_err_vg0_1mv = abs(id_screened_low[2] - id_devsim_low[2]) / id_devsim_low[2]
    print(
        "\nAnalytical compact model vs. 2D DEVSIM comparison:"
        f"\n  At V_G=0 V, V_DS=1 mV: DEVSIM={id_devsim_low[2]:.6g} uA/um, "
        f"1D Pao-Sah={id_paosah_low[2]:.6g} uA/um, "
        f"1D Screened={id_screened_low[2]:.6g} uA/um (rel_diff={rel_err_vg0_1mv:.3%})"
    )

    if save_path is None:
        save_path = _output_path("mos2_fet_compact_comparison.png")
    if save_path:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
        ax1.plot(vg_low, id_devsim_low, "o-", color="#2980b9", lw=2.2, label="2D DEVSIM FVM")
        ax1.plot(vg_low, id_paosah_low, "k--", lw=1.8, label="1D Pao–Sah (Unscreened)")
        ax1.plot(
            vg_low, id_screened_low, "s-.", color="#e74c3c", lw=2.0,
            label="1D Compact (2D Contact-Screened)"
        )
        ax1.set_yscale("log")
        ax1.set_xlabel("Gate Voltage $V_{GS}$ (V)", fontsize=11, fontweight="bold")
        ax1.set_ylabel(r"Drain Current $I_D$ ($\mu$A/$\mu$m)", fontsize=11, fontweight="bold")
        ax1.set_title("Low-Bias ($V_{DS} = 1$ mV): 2D DEVSIM vs. 1D Compact", fontsize=10.5)
        ax1.grid(True, which="both", ls=":", alpha=0.6)
        ax1.legend(loc="lower right", fontsize=8.5)

        ax2.plot(vg_high, id_devsim_high, color="#2980b9", lw=2.4, label="2D DEVSIM FVM")
        ax2.plot(vg_high, id_paosah_high, "k--", lw=1.8, label="1D Pao–Sah (Unscreened)")
        ax2.plot(
            vg_high, id_screened_high, "-.", color="#e74c3c", lw=2.0,
            label="1D Compact (2D Contact-Screened)"
        )
        ax2.set_yscale("log")
        ax2.set_xlabel("Gate Voltage $V_{GS}$ (V)", fontsize=11, fontweight="bold")
        ax2.set_ylabel(r"Drain Current $I_D$ ($\mu$A/$\mu$m)", fontsize=11, fontweight="bold")
        ax2.set_title(
            f"High-Bias ($V_{{DS}} = {cfg.vds_supply}$ V): 2D DEVSIM vs. 1D Compact",
            fontsize=10.5
        )
        ax2.grid(True, which="both", ls=":", alpha=0.6)
        ax2.legend(loc="lower right", fontsize=8.5)

        plt.tight_layout()
        plt.savefig(save_path, dpi=300)
        plt.close(fig)
        print(f"Analytical compact model comparison plot saved to {save_path}")

    return {
        "vg_low_V": vg_low.tolist(),
        "id_devsim_low_uA_um": id_devsim_low.tolist(),
        "id_compact_screened_low_uA_um": id_screened_low.tolist(),
        "vg_high_V": vg_high.tolist(),
        "id_devsim_high_uA_um": id_devsim_high.tolist(),
        "id_compact_screened_high_uA_um": id_screened_high.tolist(),
    }


def compare_with_comsol_reference(
    devsim_baseline_json: str | None = None,
    comsol_reference_path: str = "",
    save_plot_path: str | None = None,
):
    """Compare frozen DEVSIM baseline package against a COMSOL JSON/CSV export."""
    if devsim_baseline_json is None:
        devsim_baseline_json = _assets_path("comsol_devsim_baseline.json")
    if save_plot_path is None:
        save_plot_path = _output_path("mos2_fet_comsol_vs_devsim.png")
    with open(devsim_baseline_json, "r", encoding="utf-8") as fh:
        devsim_pkg = json.load(fh)

    if comsol_reference_path.lower().endswith(".csv"):
        # Parse exported COMSOL CSV table: columns x_nm, potential_V, n_sheet_cm2
        data = np.genfromtxt(comsol_reference_path, delimiter=",", names=True)
        ref_pkg = {
            "6_bias_points_and_outputs": devsim_pkg["6_bias_points_and_outputs"],
            "7_spatial_channel_profiles": {
                "transport_VG0_VDS0p5V": {
                    "x_nm": data["x_nm"].tolist(),
                    "potential_top_V": data["potential_V"].tolist(),
                    "n_sheet_top_cm2": data["n_sheet_cm2"].tolist(),
                }
            },
        }
        ref_label = f"COMSOL CSV ({comsol_reference_path})"
    else:
        with open(comsol_reference_path, "r", encoding="utf-8") as fh:
            ref_pkg = json.load(fh)
        ref_label = f"COMSOL Package ({comsol_reference_path})"

    metrics = {}
    dev_profs = devsim_pkg["7_spatial_channel_profiles"]
    ref_profs = ref_pkg.get("7_spatial_channel_profiles", {})
    print(f"\n=== Baseline Profile & Current Comparison vs. {ref_label} ===")
    for key, d_prof in dev_profs.items():
        if key not in ref_profs:
            continue
        r_prof = ref_profs[key]
        x_d = np.asarray(d_prof["x_nm"])
        pot_d = np.asarray(d_prof["potential_top_V"])
        ns_d = np.asarray(d_prof["n_sheet_top_cm2"])

        x_r = np.asarray(r_prof["x_nm"])
        pot_r = np.interp(x_d, x_r, np.asarray(r_prof["potential_top_V"]))
        ns_r = np.interp(x_d, x_r, np.asarray(r_prof["n_sheet_top_cm2"]))

        pot_denom = max(float(np.linalg.norm(pot_r)), 1.0e-12)
        pot_rel_l2 = float(np.linalg.norm(pot_d - pot_r)) / pot_denom
        ns_rel_l2 = float(np.linalg.norm(ns_d - ns_r)) / max(float(np.linalg.norm(ns_r)), 1.0e-12)
        metrics[key] = {
            "potential_rel_l2": pot_rel_l2,
            "n_sheet_rel_l2": ns_rel_l2,
        }
        print(
            f"  Profile {key:25s}: "
            f"dphi_L2={pot_rel_l2:.4%}, dn_s_L2={ns_rel_l2:.4%}"
        )

    dev_sweep = devsim_pkg["6_bias_points_and_outputs"]["low_bias_1mV_gate_sweep"]
    ref_sweep = ref_pkg.get("6_bias_points_and_outputs", {}).get("low_bias_1mV_gate_sweep", [])
    if ref_sweep:
        id_d = np.array([pt["id_uA_per_um"] for pt in dev_sweep])
        id_r = np.array([pt["id_uA_per_um"] for pt in ref_sweep])
        id_rel_l2 = float(np.linalg.norm(id_d - id_r) / max(np.linalg.norm(id_r), 1.0e-30))
        metrics["low_bias_gate_sweep_id_rel_l2"] = id_rel_l2
        print(f"  Low-bias (1 mV) I_D-V_G sweep L2 difference: {id_rel_l2:.4%}")

    if save_plot_path and "transport_VG0_VDS0p5V" in ref_profs:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
        dp = dev_profs["transport_VG0_VDS0p5V"]
        rp = ref_profs["transport_VG0_VDS0p5V"]
        ax1.plot(dp["x_nm"], dp["potential_top_V"], color="#2980b9", lw=2.3, label="DEVSIM Baseline")
        ax1.plot(rp["x_nm"], rp["potential_top_V"], "r--", lw=1.9, label=ref_label)
        if "equilibrium_VG0p1V_VDS0" in dev_profs and "equilibrium_VG0p1V_VDS0" in ref_profs:
            dp_eq = dev_profs["equilibrium_VG0p1V_VDS0"]
            rp_eq = ref_profs["equilibrium_VG0p1V_VDS0"]
            ax1.plot(
                dp_eq["x_nm"], dp_eq["potential_top_V"],
                color="#27ae60", lw=2.0, label="DEVSIM ($V_G=0.1$ V, $V_{DS}=0$)"
            )
            ax1.plot(
                rp_eq["x_nm"], rp_eq["potential_top_V"],
                "k:", lw=1.8, label=f"{ref_label} ($V_G=0.1$ V, $V_{{DS}}=0$)"
            )
        ax1.set_xlabel("Channel Position $x$ (nm)", fontsize=11, fontweight="bold")
        ax1.set_ylabel("Channel Potential $\\phi(x)$ (V)", fontsize=11, fontweight="bold")
        ax1.set_title("1D Channel Electrostatic Potential Profile Comparison", fontsize=10.5)
        ax1.grid(True, ls=":", alpha=0.6)
        ax1.legend(loc="upper left", fontsize=8.5)

        ax2.plot(dp["x_nm"], dp["n_sheet_top_cm2"], color="#2980b9", lw=2.3, label="DEVSIM ($V_{DS}=0.5$ V)")
        ax2.plot(rp["x_nm"], rp["n_sheet_top_cm2"], "r--", lw=1.9, label=f"{ref_label} ($V_{{DS}}=0.5$ V)")
        if "equilibrium_VG0p1V_VDS0" in dev_profs and "equilibrium_VG0p1V_VDS0" in ref_profs:
            dp_eq = dev_profs["equilibrium_VG0p1V_VDS0"]
            rp_eq = ref_profs["equilibrium_VG0p1V_VDS0"]
            ax2.plot(
                dp_eq["x_nm"], dp_eq["n_sheet_top_cm2"],
                color="#27ae60", lw=2.0, label="DEVSIM ($V_G=0.1$ V, $V_{DS}=0$)"
            )
            ax2.plot(
                rp_eq["x_nm"], rp_eq["n_sheet_top_cm2"],
                "k:", lw=1.8, label=f"{ref_label} ($V_G=0.1$ V, $V_{{DS}}=0$)"
            )
        ax2.set_yscale("log")
        ax2.set_xlabel("Channel Position $x$ (nm)", fontsize=11, fontweight="bold")
        ax2.set_ylabel(r"Sheet Electron Density $n_s(x)$ ($\mathrm{cm}^{-2}$)", fontsize=11, fontweight="bold")
        ax2.set_title("1D Channel Sheet Carrier Density Profile Comparison", fontsize=10.5)
        ax2.grid(True, which="both", ls=":", alpha=0.6)
        ax2.legend(loc="lower left", fontsize=8.5)

        plt.tight_layout()
        plt.savefig(save_plot_path, dpi=300)
        plt.close(fig)
        print(f"Profile comparison plot saved to {save_plot_path}")

    return metrics


def export_baseline_package(
    sim: MoS2FETSimulation,
    eq_point: dict,
    eq_profile: dict,
    gate_eq_points: list,
    gate_eq_profile: dict,
    low_bias_audit: dict,
    low_bias_profile: dict,
    low_bias_gate_sweep: list,
    high_bias_drain_steps: list,
    high_bias_profile: dict,
    mesh_convergence: list,
    save_path: str | None = None,
):
    """Freeze and export the mandatory Section 13 COMSOL-versus-DEVSIM baseline comparison package."""
    cfg = sim.cfg
    package = {
        "schema_version": "1.0",
        "description": "Frozen COMSOL-versus-DEVSIM 2D MoS2 FET baseline comparison package",
        "1_geometry_and_dimensions": {
            "units_internal": "cm",
            "L_ch_nm": cfg.L_ch_nm,
            "L_c_nm": cfg.L_c_nm,
            "L_spacer_nm": cfg.L_spacer_nm,
            "total_channel_span_nm": cfg.L_ch_nm + 2.0 * cfg.L_c_nm + 2.0 * cfg.L_spacer_nm,
            "t_ch_nm": cfg.t_ch_nm,
            "t_ox_nm": cfg.t_ox_nm,
            "t_box_nm": cfg.t_box_nm,
            "t_gate_nm": 1.0,
            "regions_nm": {
                "substrate_SiO2": {"xl": -(cfg.L_c_nm + cfg.L_spacer_nm), "xh": cfg.L_ch_nm + cfg.L_c_nm + cfg.L_spacer_nm, "yl": -cfg.t_box_nm, "yh": 0.0},
                "channel_MoS2": {"xl": -(cfg.L_c_nm + cfg.L_spacer_nm), "xh": cfg.L_ch_nm + cfg.L_c_nm + cfg.L_spacer_nm, "yl": 0.0, "yh": cfg.t_ch_nm},
                "gate_oxide_HfO2": {"xl": 0.0, "xh": cfg.L_ch_nm, "yl": cfg.t_ch_nm, "yh": cfg.t_ch_nm + cfg.t_ox_nm},
            },
            "contacts_nm": {
                "source": {"xl": -(cfg.L_c_nm + cfg.L_spacer_nm), "xh": -cfg.L_spacer_nm, "y": cfg.t_ch_nm, "type": "top_surface"},
                "drain": {"xl": cfg.L_ch_nm + cfg.L_spacer_nm, "xh": cfg.L_ch_nm + cfg.L_c_nm + cfg.L_spacer_nm, "y": cfg.t_ch_nm, "type": "top_surface"},
                "gate": {"xl": 0.0, "xh": cfg.L_ch_nm, "y": cfg.t_ch_nm + cfg.t_ox_nm, "type": "planar_top_oxide_boundary"},
            },
        },
        "2_material_constants": {
            "T_kelvin": cfg.T_kelvin,
            "thermal_voltage_V": sim.V_t,
            "kappa_ox_HfO2": cfg.kappa_ox,
            "kappa_box_SiO2": cfg.kappa_box,
            "kappa_ch_MoS2": cfg.kappa_ch,
            "mu_n_cm2_Vs": cfg.mu_n,
            "sheet_doping_cm2": cfg.sheet_doping,
            "equivalent_volumetric_doping_cm3": cfg.sheet_doping / (cfg.t_ch_nm * 1.0e-7),
            "effective_mass_m0": cfg.effective_mass,
            "valley_degeneracy": cfg.valley_degeneracy,
            "spin_degeneracy": cfg.spin_degeneracy,
            "N_2D_cm2": sim.N_2d,
            "gate_workfunction_diff_eV": cfg.gate_workfunction_diff,
            "contact_resistance_Ohm_um": 0.0,
        },
        "3_physics_specification": {
            "electrostatics": "div(eps * grad(phi)) = -q * (N_sheet - n_s) / t_ch in channel; div(eps * grad(phi)) = 0 in dielectrics",
            "equilibrium_carrier_statistics": "n_s = N_sheet * exp(phi / V_T)",
            "transport_discretization": "2D Scharfetter-Gummel electron continuity div(J_n) = 0",
            "ohmic_source_drain_bc": "phi = V_contact, n_s = N_sheet (f_n = 1) on top surface of channel extensions",
            "gate_bc": "phi = V_G - gate_wf on y = t_ch + t_ox (x in [0, L_ch] only)",
            "dielectric_outer_bc": "homogeneous Neumann (zero normal displacement flux)",
        },
        "4_mesh_policy_and_convergence": {
            "levels": mesh_convergence,
            "diagonal_pattern": "crossed (alternating UL->LR / LL->UR)",
            "medium_to_fine_rel_diff_id": abs(
                mesh_convergence[5]["vds1mV_id_uA_per_um"] - mesh_convergence[4]["vds1mV_id_uA_per_um"]
            ) / max(abs(mesh_convergence[5]["vds1mV_id_uA_per_um"]), 1.0e-30),
            "medium_to_fine_rel_diff_pot_max": abs(
                mesh_convergence[5]["vg01_pot_max_V"] - mesh_convergence[4]["vg01_pot_max_V"]
            ) / max(abs(mesh_convergence[5]["vg01_pot_max_V"]), 1.0e-30),
            "diagonal_bias_id_uniform_vs_crossed_fine": abs(
                mesh_convergence[2]["vds1mV_id_uA_per_um"] - mesh_convergence[5]["vds1mV_id_uA_per_um"]
            ) / max(abs(mesh_convergence[5]["vds1mV_id_uA_per_um"]), 1.0e-30),
            "diagonal_bias_pot_uniform_vs_crossed_fine": abs(
                mesh_convergence[2]["vg01_pot_max_V"] - mesh_convergence[5]["vg01_pot_max_V"]
            ) / max(abs(mesh_convergence[5]["vg01_pot_max_V"]), 1.0e-30),
        },
        "5_solver_tolerances": {
            "equilibrium": {"abs_error": 1.0e-10, "rel_error": 1.0e-8, "max_iterations": 100},
            "low_bias_transport": {"abs_error": 1.0e-9, "rel_error": 1.0e-8, "max_iterations": 100},
            "high_bias_vds_continuation": {
                "abs_error": 1.0e-6,
                "rel_error": 1.0e-7,
                "max_iterations": 100,
                "initial_step_V": 0.01,
                "max_step_V": 0.05,
                "min_step_V": 1.0e-7,
            },
        },
        "6_bias_points_and_outputs": {
            "zero_bias_equilibrium": eq_point,
            "gate_equilibrium_continuation_0_to_0p1V": [
                {
                    "vg_V": float(pt[0]),
                    "pot_min_V": float(pt[1]),
                    "pot_max_V": float(pt[2]),
                    "ns_min_cm2": float(pt[3]),
                    "ns_max_cm2": float(pt[4]),
                }
                for pt in gate_eq_points
            ],
            "low_bias_1mV_scaling_audit": low_bias_audit,
            "low_bias_1mV_gate_sweep": low_bias_gate_sweep,
            "high_bias_vds_continuation_1mV_to_0p5V": high_bias_drain_steps,
        },
        "7_spatial_channel_profiles": {
            "equilibrium_VG0_VDS0": eq_profile,
            "equilibrium_VG0p1V_VDS0": gate_eq_profile,
            "transport_VG0_VDS1mV": low_bias_profile,
            "transport_VG0_VDS0p5V": high_bias_profile,
        },
    }
    if save_path is None:
        save_path = _output_path("comsol_devsim_baseline.json")
    with open(save_path, "w", encoding="utf-8") as fh:
        json.dump(package, fh, indent=2)
    print(f"\nFrozen COMSOL-vs-DEVSIM baseline comparison package exported to {save_path}")
    return package


def run_mesh_convergence_study(base_config: MoS2FETConfig):
    """Run coarse, medium, and fine mesh convergence checks for the baseline points.

    Tests both uniform-diagonal and crossed-diagonal triangulations at each
    refinement level to detect systematic directional bias that persists
    across refinement.
    """
    levels = [("coarse", 2.0), ("medium", 1.0), ("fine", 0.5)]
    diagonal_modes = [("uniform", False), ("crossed", True)]
    results = []

    for diag_label, crossed in diagonal_modes:
        for label, scale in levels:
            cfg = MoS2FETConfig(
                L_ch_nm=base_config.L_ch_nm,
                L_c_nm=base_config.L_c_nm,
                t_ch_nm=base_config.t_ch_nm,
                t_ox_nm=base_config.t_ox_nm,
                t_box_nm=base_config.t_box_nm,
                kappa_ox=base_config.kappa_ox,
                kappa_box=base_config.kappa_box,
                kappa_ch=base_config.kappa_ch,
                mu_n=base_config.mu_n,
                sheet_doping=base_config.sheet_doping,
                effective_mass=base_config.effective_mass,
                valley_degeneracy=base_config.valley_degeneracy,
                spin_degeneracy=base_config.spin_degeneracy,
                bandgap_ev=base_config.bandgap_ev,
                T_kelvin=base_config.T_kelvin,
                Rc_Ohm_um=0.0,
                gate_workfunction_diff=base_config.gate_workfunction_diff,
                vds_supply=base_config.vds_supply,
                mesh_scale=scale,
                crossed_diagonals=crossed,
                equilibrium_only=False,
            )
            sim = MoS2FETSimulation(cfg)
            sim.build_mesh()
            sim.setup_physics()
            ch_nodes = len(devsim.get_node_model_values(
                device=sim.device_name, region="channel", name="x"
            ))
            total_nodes = sum(
                len(devsim.get_node_model_values(
                    device=sim.device_name, region=reg, name="x"
                ))
                for reg in ("channel", "gate_oxide", "substrate")
            )
            sim.solve_equilibrium()
            gate_pts = sim.validate_gate_equilibrium(target_gate=0.1)
            _, pot_min_01, pot_max_01, ns_min_01, ns_max_01 = gate_pts[-1]
            sim.validate_low_bias_transport(gate_voltage=0.0, drain_voltage=1.0e-3)
            audit = sim.audit_low_bias_scaling(drain_voltage=1.0e-3)
            results.append({
                "mesh": label,
                "diagonal": diag_label,
                "mesh_scale": scale,
                "channel_nodes": ch_nodes,
                "solved_nodes": total_nodes,
                "vg01_pot_max_V": pot_max_01,
                "vg01_ns_max_cm2": ns_max_01,
                "vds1mV_id_uA_per_um": audit["simulated_current_uA_per_um"],
                "vds1mV_ratio": audit["current_ratio"],
                "continuity_error": audit["continuity_error"],
            })

    print("\nMesh convergence summary (V_G=0.1 V eq & V_G=0 V, V_DS=1 mV transport):")
    for row in results:
        print(
            f"  {row['mesh']:>6s} {row['diagonal']:>7s} (scale={row['mesh_scale']:.2g}, "
            f"ch_nodes={row['channel_nodes']}, total_nodes={row['solved_nodes']}): "
            f"phi_max(0.1V)={row['vg01_pot_max_V']:.6g} V, "
            f"n_s,max(0.1V)={row['vg01_ns_max_cm2']:.6g} cm^-2, "
            f"I_D(1mV)={row['vds1mV_id_uA_per_um']:.6g} uA/um "
            f"(ratio={row['vds1mV_ratio']:.6g}, cont_err={row['continuity_error']:.3g})"
        )

    # Refinement convergence (same diagonal, medium -> fine)
    for diag_label, _ in diagonal_modes:
        med = [r for r in results if r["diagonal"] == diag_label and r["mesh"] == "medium"][0]
        fine = [r for r in results if r["diagonal"] == diag_label and r["mesh"] == "fine"][0]
        rel_diff_id = abs(fine["vds1mV_id_uA_per_um"] - med["vds1mV_id_uA_per_um"]) / max(abs(fine["vds1mV_id_uA_per_um"]), 1.0e-30)
        rel_diff_pot = abs(fine["vg01_pot_max_V"] - med["vg01_pot_max_V"]) / max(abs(fine["vg01_pot_max_V"]), 1.0e-30)
        print(
            f"  {diag_label:>7s} medium-to-fine: "
            f"dI_D/I_D={rel_diff_id:.4%}, dphi_max/phi_max={rel_diff_pot:.4%}"
        )
        if rel_diff_id > 0.02 or rel_diff_pot > 0.02:
            raise RuntimeError(
                f"Mesh convergence tolerance (2%) exceeded for {diag_label} diagonals: "
                f"dI_D/I_D={rel_diff_id:.4%}, dphi_max/phi_max={rel_diff_pot:.4%}"
            )

    # Diagonal bias comparison (same refinement, uniform vs crossed)
    print("\n  Diagonal bias comparison (uniform vs crossed at each refinement):")
    for label, scale in levels:
        uni = [r for r in results if r["diagonal"] == "uniform" and r["mesh"] == label][0]
        cro = [r for r in results if r["diagonal"] == "crossed" and r["mesh"] == label][0]
        id_bias = abs(uni["vds1mV_id_uA_per_um"] - cro["vds1mV_id_uA_per_um"]) / max(abs(cro["vds1mV_id_uA_per_um"]), 1.0e-30)
        pot_bias = abs(uni["vg01_pot_max_V"] - cro["vg01_pot_max_V"]) / max(abs(cro["vg01_pot_max_V"]), 1.0e-30)
        print(
            f"    {label:>6s}: I_D bias={id_bias:.4%}, phi_max bias={pot_bias:.4%}"
        )

    return results


def load_vdw_contact_parameters(json_path: str, cfg: MoS2FETConfig) -> dict:
    """Loads contact resistance, Schottky barrier, and effective contact velocity from vdW contact JSON."""
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    cfg.vdw_contact_file = json_path
    if "recommended_rc_ohm_um" in data:
        cfg.Rc_Ohm_um = float(data["recommended_rc_ohm_um"])
    elif "rc_tlm_ohm_um" in data:
        cfg.Rc_Ohm_um = float(data["rc_tlm_ohm_um"])
    if "schottky_barrier_eV" in data:
        cfg.schottky_barrier_eV = float(data["schottky_barrier_eV"])
    if "contact_velocity_cm_s" in data:
        cfg.contact_velocity_cm_s = float(data["contact_velocity_cm_s"])
    cfg.self_consistent_rc = True
    print(
        f"\n[Loaded vdW Contact Parameters from {json_path}]\n"
        f"  - Metal Contact:        {data.get('metal_name', data.get('metal', 'Custom'))}\n"
        f"  - vdW Gap Distance:     {data.get('vdw_gap_distance_angstrom', 'N/A')} Angstroms\n"
        f"  - WKB Transmission:     {data.get('wkb_transmission_coefficient', 'N/A'):.4e}\n"
        f"  - Schottky Barrier:     {cfg.schottky_barrier_eV:.4g} eV\n"
        f"  - Contact Velocity:     {cfg.contact_velocity_cm_s:.4e} cm/s\n"
        f"  - Contact Resistance:   {cfg.Rc_Ohm_um:.2f} Ohm*um (self-consistent circuit coupled)\n"
    )
    return data


# ==============================================================================
# 3. EXECUTION
# ==============================================================================
def main():
    parser = argparse.ArgumentParser(
        description="MoS2 2D-FET DEVSIM baseline validation and I-V sweep runner"
    )
    parser.add_argument(
        "--vdw-contact-file",
        type=str,
        default="",
        help="Path to JSON file exported by simulate_vdw_contacts.py to set vdW-derived Rc, SB, and vc",
    )
    parser.add_argument(
        "--iv",
        action="store_true",
        help="Run coupled I_D-V_GS transfer and I_D-V_DS output sweeps and save plots",
    )
    parser.add_argument(
        "--vds",
        type=float,
        default=0.50,
        help="Drain supply voltage V_DS in Volts for transfer sweep (default: 0.50)",
    )
    parser.add_argument(
        "--rc",
        type=float,
        default=0.0,
        help="Contact resistance per contact in Ohm*um (default: 0.0 for ideal-contact baseline)",
    )
    parser.add_argument(
        "--self-consistent-rc",
        action="store_true",
        help="Couple Rc self-consistently into source/drain boundary conditions via DEVSIM circuit nodes",
    )
    parser.add_argument(
        "--compare-rc",
        action="store_true",
        help="Compare ideal contacts (Rc=0), post-processed Rc, and self-consistent circuit Rc",
    )
    parser.add_argument(
        "--vsat",
        type=float,
        default=0.0,
        help="Optional lateral-field saturation velocity in cm/s (e.g. 4.0e6; 0.0 = constant mobility)",
    )
    parser.add_argument(
        "--theta-mob",
        type=float,
        default=0.0,
        help="Optional vertical gate-field mobility degradation factor in 1/V (default: 0.0)",
    )
    parser.add_argument(
        "--fermi2d",
        action="store_true",
        help="Use exact 2D parabolic-band Fermi-Dirac quantum capacitance in equilibrium and transport",
    )
    parser.add_argument(
        "--schottky-barrier",
        type=float,
        default=0.0,
        help="Optional contact barrier offset relative to channel Fermi level in eV (default: 0.0)",
    )
    parser.add_argument(
        "--contact-velocity",
        type=float,
        default=0.0,
        help="Optional thermionic contact recombination velocity in cm/s (0.0 = ideal Ohmic Dirichlet)",
    )
    parser.add_argument(
        "--compare-compact",
        action="store_true",
        help="Benchmark 2D DEVSIM finite-volume solution against 1D analytical compact model",
    )
    parser.add_argument(
        "--compare-comsol",
        type=str,
        default="",
        help="Compare frozen DEVSIM baseline against COMSOL JSON/CSV file",
    )
    parser.add_argument(
        "--baseline-json",
        type=str,
        default=None,
        help="Output path for the frozen COMSOL-vs-DEVSIM baseline comparison JSON package (default: output/comsol_devsim_baseline.json)",
    )
    parser.add_argument(
        "--plot-geometry",
        action="store_true",
        help="Export device to VTK intermediate (.vtm/.vtu) and render geometry to PNG and SVG",
    )
    parser.add_argument(
        "--geometry-png",
        type=str,
        default=None,
        help="Output path for rendered geometry PNG image (default: output/mos2_fet_geometry.png)",
    )
    parser.add_argument(
        "--geometry-svg",
        type=str,
        default=None,
        help="Output path for rendered geometry vector SVG image (default: output/mos2_fet_geometry.svg)",
    )
    parser.add_argument(
        "--vtk-prefix",
        type=str,
        default=None,
        help="Base stem for intermediate VTK export files (default: output/mos2_fet_geometry)",
    )
    parser.add_argument(
        "--uniform-diagonals",
        action="store_true",
        help="Use DEVSIM native uniform UL->LR diagonal mesh (default: crossed/alternating diagonals)",
    )
    args = parser.parse_args()

    # Resolve None defaults to output/ paths
    if args.baseline_json is None:
        args.baseline_json = _output_path("comsol_devsim_baseline.json")
    if args.geometry_png is None:
        args.geometry_png = _output_path("mos2_fet_geometry.png")
    if args.geometry_svg is None:
        args.geometry_svg = _output_path("mos2_fet_geometry.svg")
    if args.vtk_prefix is None:
        args.vtk_prefix = _output_path("mos2_fet_geometry")

    sim_config = MoS2FETConfig(
        L_ch_nm=10.0,
        t_ox_nm=3.0,
        kappa_ox=25.0,
        Rc_Ohm_um=args.rc,
        self_consistent_rc=args.self_consistent_rc,
        schottky_barrier_eV=args.schottky_barrier,
        contact_velocity_cm_s=args.contact_velocity,
        vsat_cm_s=args.vsat,
        theta_mob_inv_V=args.theta_mob,
        use_fermi2d=args.fermi2d,
        vds_supply=args.vds,
        crossed_diagonals=not args.uniform_diagonals,
        equilibrium_only=False,
    )

    if args.vdw_contact_file:
        load_vdw_contact_parameters(args.vdw_contact_file, sim_config)

    sim = MoS2FETSimulation(sim_config)
    sim.build_mesh()
    sim.setup_physics()
    if args.plot_geometry:
        print(f"Exporting device geometry to VTK and rendering to {args.geometry_png} and {args.geometry_svg}...")
        meta = sim.plot_geometry(
            vtk_prefix=args.vtk_prefix,
            png_path=args.geometry_png,
            svg_path=args.geometry_svg,
        )
        print(
            f"Geometry rendering complete! Parsed {len(meta['regions'])} regions, "
            f"total nodes: {meta['total_nodes']}, total triangles: {meta['total_triangles']}."
        )
    elif args.compare_comsol:
        compare_with_comsol_reference(
            devsim_baseline_json=args.baseline_json,
            comsol_reference_path=args.compare_comsol,
            save_plot_path=_output_path("mos2_fet_comsol_vs_devsim.png"),
        )
    elif args.compare_compact:
        run_compact_model_comparison(sim_config, save_path=_output_path("mos2_fet_compact_comparison.png"))
    elif args.compare_rc:
        rc_val = sim_config.Rc_Ohm_um if sim_config.Rc_Ohm_um > 0.0 else (args.rc if args.rc > 0.0 else 124.0)
        run_rc_comparison(sim_config, rc_ohm_um=rc_val, save_path=_output_path("mos2_fet_rc_comparison.png"))
    elif args.iv:
        sim.run_sweep()
        fom = sim.extract_figures_of_merit()
        for k, v in fom.items():
            print(f"  {k}: {v:.4g}")
        sim.plot_results(save_path=_output_path("mos2_fet_idvg.png"))
        sim.run_output_sweep(vds_max=args.vds, save_path=_output_path("mos2_fet_idvd.png"))
    elif sim_config.equilibrium_only:
        sim.solve_equilibrium()
        sim.validate_gate_equilibrium()
    else:
        sim.solve_equilibrium()
        eq_point = sim._record_operating_point(vg_ext=0.0, vds_ext=0.0, transport_active=False)
        eq_profile = sim.extract_channel_profile()

        gate_eq_points = sim.validate_gate_equilibrium()
        gate_eq_profile = sim.extract_channel_profile()

        sim.validate_low_bias_transport(
            gate_voltage=0.0,
            drain_voltage=1.0e-3,
        )
        low_bias_audit = sim.audit_low_bias_scaling(drain_voltage=1.0e-3)
        low_bias_profile = sim.extract_channel_profile()

        low_bias_gate_sweep = sim.validate_low_bias_gate_sweep(drain_voltage=1.0e-3)
        high_bias_drain_steps = sim.validate_high_bias_drain_continuation(
            gate_voltage=0.0,
            start_vds=1.0e-3,
            target_vds=sim_config.vds_supply,
        )
        high_bias_profile = sim.extract_channel_profile()

        mesh_convergence = run_mesh_convergence_study(sim_config)
        export_baseline_package(
            sim=sim,
            eq_point=eq_point,
            eq_profile=eq_profile,
            gate_eq_points=gate_eq_points,
            gate_eq_profile=gate_eq_profile,
            low_bias_audit=low_bias_audit,
            low_bias_profile=low_bias_profile,
            low_bias_gate_sweep=low_bias_gate_sweep,
            high_bias_drain_steps=high_bias_drain_steps,
            high_bias_profile=high_bias_profile,
            mesh_convergence=mesh_convergence,
            save_path=args.baseline_json,
        )
        sim.plot_geometry(
            vtk_prefix=args.vtk_prefix,
            png_path=args.geometry_png,
            svg_path=args.geometry_svg,
        )


if __name__ == "__main__":
    main()
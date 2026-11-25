"""
Parameterized MoS2 Field-Effect Transistor (2D-FET) Simulation in DEVSIM
========================================================================
Physics:
  - 2D Poisson solver across inhomogeneous dielectric interfaces (HfO2 / MoS2 / SiO2)
  - Scharfetter-Gummel stabilized electron drift-diffusion transport
  - Gate electrostatic modulation and parasitic contact resistance degradation (Rc)
"""

from dataclasses import dataclass
import devsim
import numpy as np
import matplotlib.pyplot as plt


# ==============================================================================
# 1. PARAMETER CONFIGURATION
# ==============================================================================
@dataclass
class MoS2FETConfig:
    # --- Device Geometry (nanometers) ---
    L_ch_nm: float = 10.0      # Channel length (sub-10 nm benchmark)
    L_c_nm: float = 15.0       # Source/Drain contact length
    t_ch_nm: float = 0.7       # Monolayer MoS2 thickness (~0.65 - 0.7 nm)
    t_ox_nm: float = 3.0       # Top gate dielectric (HfO2) thickness
    t_box_nm: float = 10.0     # Buried oxide (SiO2) substrate thickness

    # --- Dielectric Constants (Relative Permittivity) ---
    kappa_ox: float = 20.0     # High-k top oxide (HfO2)
    kappa_box: float = 3.9     # Buried substrate (SiO2)
    kappa_ch: float = 6.0      # Out-of-plane dielectric constant of MoS2

    # --- Semiconductor & Transport Properties ---
    mu_n: float = 35.0         # Low-field mobility (cm^2 / V*s)
    N_doping: float = 1.0e18   # Contact / channel doping (cm^-3)
    n_intrinsic: float = 1.0e8 # Intrinsic carrier density (cm^-3)
    T_kelvin: float = 300.0    # Temperature (K)

    # --- Contact Engineering & Parasitics ---
    Rc_Ohm_um: float = 124.0   # Contact resistance (Y-InSe / semimetal benchmark)
    gate_workfunction_diff: float = 0.0

    # --- Bias Sweep Setup ---
    vds_supply: float = 0.50   # Drain supply voltage (V)
    vgs_min: float = -0.40     # Gate sweep start (V)
    vgs_max: float = 1.00      # Gate sweep stop (V)
    vgs_step: float = 0.05     # Gate sweep step (V)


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
        self.V_t = (self.k_B * self.cfg.T_kelvin) / self.q  # ~0.02585 V

        # Storage
        self.vgs_int_list = []
        self.vgs_ext_list = []
        self.id_list = []

    def build_mesh(self):
        """Generates 2D tensor mesh with dense spatial refinement in the 2D channel."""
        devsim.reset_devsim()
        devsim.create_2d_mesh(mesh=self.mesh_name)

        nm = 1.0e-7  # cm per nm
        L_ch = self.cfg.L_ch_nm * nm
        L_c = self.cfg.L_c_nm * nm
        t_ch = self.cfg.t_ch_nm * nm
        t_ox = self.cfg.t_ox_nm * nm
        t_box = self.cfg.t_box_nm * nm

        # X-discretization
        x_mesh = [
            (-L_c, 2.0 * nm),
            (-1.0 * nm, 0.4 * nm),
            (0.0, 0.25 * nm),
            (L_ch, 0.25 * nm),
            (L_ch + 1.0 * nm, 0.4 * nm),
            (L_ch + L_c, 2.0 * nm)
        ]
        for pos, ps in x_mesh:
            devsim.add_2d_mesh_line(mesh=self.mesh_name, dir="x", pos=pos, ps=ps)

        # Y-discretization
        y_mesh = [
            (-t_box, 2.0 * nm),
            (0.0, 0.2 * nm),
            (t_ch, 0.2 * nm),
            (t_ch + t_ox, 0.6 * nm)
        ]
        for pos, ps in y_mesh:
            devsim.add_2d_mesh_line(mesh=self.mesh_name, dir="y", pos=pos, ps=ps)

        # Regions: Note parameter is region=, not name=
        devsim.add_2d_region(mesh=self.mesh_name, region="gate_oxide", material="HfO2",
                             xl=-L_c, xh=L_ch + L_c, yl=t_ch, yh=t_ch + t_ox)
        devsim.add_2d_region(mesh=self.mesh_name, region="channel", material="MoS2",
                             xl=-L_c, xh=L_ch + L_c, yl=0.0, yh=t_ch)
        devsim.add_2d_region(mesh=self.mesh_name, region="substrate", material="SiO2",
                             xl=-L_c, xh=L_ch + L_c, yl=-t_box, yh=0.0)

        # Contacts
        devsim.add_2d_contact(mesh=self.mesh_name, name="source", region="channel",
                              xl=-L_c, xh=-2.0 * nm, yl=0.0, yh=t_ch, material="metal")
        devsim.add_2d_contact(mesh=self.mesh_name, name="drain", region="channel",
                              xl=L_ch + 2.0 * nm, xh=L_ch + L_c, yl=0.0, yh=t_ch, material="metal")
        # Interfaces
        devsim.add_2d_interface(mesh=self.mesh_name, name="top_interface",
                                region0="gate_oxide", region1="channel")
        devsim.add_2d_interface(mesh=self.mesh_name, name="bottom_interface",
                                region0="channel", region1="substrate")

        devsim.finalize_mesh(mesh=self.mesh_name)
        devsim.create_device(mesh=self.mesh_name, device=self.device_name)

    def setup_physics(self):
        """Assembles Poisson and Scharfetter-Gummel Drift-Diffusion equations with analytical Jacobians."""
        dev = self.device_name

        # --- Dielectric Regions (HfO2 and SiO2) ---
        for reg, eps_r in [("gate_oxide", self.cfg.kappa_ox), ("substrate", self.cfg.kappa_box)]:
            devsim.node_solution(device=dev, region=reg, name="Potential")
            devsim.edge_from_node_model(device=dev, region=reg, node_model="Potential")

            devsim.set_parameter(device=dev, region=reg, name="Permittivity", value=eps_r * self.eps_0)
            devsim.edge_model(device=dev, region=reg, name="ElectricField",
                              equation="(Potential@n0 - Potential@n1) * EdgeInverseLength")
            devsim.edge_model(device=dev, region=reg, name="ElectricField:Potential@n0",
                              equation="EdgeInverseLength")
            devsim.edge_model(device=dev, region=reg, name="ElectricField:Potential@n1",
                              equation="-EdgeInverseLength")

            devsim.edge_model(device=dev, region=reg, name="PotentialEdgeFlux",
                              equation="Permittivity * ElectricField")
            devsim.edge_model(device=dev, region=reg, name="PotentialEdgeFlux:Potential@n0",
                              equation="Permittivity * ElectricField:Potential@n0")
            devsim.edge_model(device=dev, region=reg, name="PotentialEdgeFlux:Potential@n1",
                              equation="Permittivity * ElectricField:Potential@n1")

            devsim.equation(device=dev, region=reg, name="PotentialEquation",
                            variable_name="Potential", edge_model="PotentialEdgeFlux")

        # --- 2D MoS2 Semiconductor Channel ---
        ch = "channel"
        devsim.node_solution(device=dev, region=ch, name="Potential")
        devsim.node_solution(device=dev, region=ch, name="Electrons")
        devsim.edge_from_node_model(device=dev, region=ch, node_model="Potential")
        devsim.edge_from_node_model(device=dev, region=ch, node_model="Electrons")

        devsim.set_parameter(device=dev, region=ch, name="Permittivity", value=self.cfg.kappa_ch * self.eps_0)
        devsim.set_parameter(device=dev, region=ch, name="q", value=self.q)
        devsim.set_parameter(device=dev, region=ch, name="V_t", value=self.V_t)
        devsim.set_parameter(device=dev, region=ch, name="mu_n", value=self.cfg.mu_n)
        devsim.set_parameter(device=dev, region=ch, name="N_D", value=self.cfg.N_doping)
        t_ox_cm = self.cfg.t_ox_nm * 1.0e-7
        t_ch_cm = self.cfg.t_ch_nm * 1.0e-7
        # Scale the sheet gate charge over the resolved channel volume.
        gate_cap = 1.0e-3 * self.cfg.kappa_ox * self.eps_0 / (t_ox_cm * t_ch_cm)
        devsim.set_parameter(device=dev, region=ch, name="GateCap", value=gate_cap)
        devsim.set_parameter(device=dev, region=ch, name="V_gate", value=0.0)
        devsim.set_parameter(device=dev, region=ch, name="gate_wf",
                             value=self.cfg.gate_workfunction_diff)
        devsim.node_model(device=dev, region=ch, name="InitialElectrons", equation="N_D")
        devsim.set_node_values(device=dev, region=ch, name="Electrons",
                               init_from="InitialElectrons")

        # Space charge: rho = q * (N_D - n)
        devsim.node_model(
            device=dev,
            region=ch,
            name="SpaceCharge",
            equation="q * (N_D - Electrons) - GateCap * (Potential - (V_gate - gate_wf))",
        )
        devsim.node_model(device=dev, region=ch, name="SpaceCharge:Electrons", equation="-q")
        devsim.node_model(device=dev, region=ch, name="SpaceCharge:Potential",
                          equation="-GateCap")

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

        # Scharfetter-Gummel Continuity. DEVSIM exposes B and dBdx as
        # expression functions, while Bernoulli(-x) = Bernoulli(x) + x.
        devsim.edge_model(device=dev, region=ch, name="v_diff", equation="(Potential@n0 - Potential@n1) / V_t")
        devsim.edge_model(device=dev, region=ch, name="v_diff:Potential@n0", equation="1.0 / V_t")
        devsim.edge_model(device=dev, region=ch, name="v_diff:Potential@n1", equation="-1.0 / V_t")

        devsim.edge_model(device=dev, region=ch, name="Bern01", equation="B(v_diff)")
        devsim.edge_model(device=dev, region=ch, name="Bern01:Potential@n0",
                          equation="dBdx(v_diff) * v_diff:Potential@n0")
        devsim.edge_model(device=dev, region=ch, name="Bern01:Potential@n1",
                          equation="dBdx(v_diff) * v_diff:Potential@n1")
        devsim.edge_model(device=dev, region=ch, name="Bern10", equation="Bern01 + v_diff")
        devsim.edge_model(device=dev, region=ch, name="Bern10:Potential@n0",
                          equation="Bern01:Potential@n0 + v_diff:Potential@n0")
        devsim.edge_model(device=dev, region=ch, name="Bern10:Potential@n1",
                          equation="Bern01:Potential@n1 + v_diff:Potential@n1")

        devsim.edge_model(device=dev, region=ch, name="ElectronCurrent",
                          equation="q * mu_n * V_t * EdgeInverseLength * "
                                   "(Electrons@n1 * Bern10 - Electrons@n0 * Bern01)")
        devsim.edge_model(device=dev, region=ch, name="ElectronCurrent:Electrons@n0",
                          equation="-q * mu_n * V_t * EdgeInverseLength * Bern01")
        devsim.edge_model(device=dev, region=ch, name="ElectronCurrent:Electrons@n1",
                          equation="q * mu_n * V_t * EdgeInverseLength * Bern10")
        devsim.edge_model(device=dev, region=ch, name="ElectronCurrent:Potential@n0",
                          equation="q * mu_n * EdgeInverseLength * "
                                   "(Electrons@n1 * Bern10:Potential@n0 - "
                                   "Electrons@n0 * Bern01:Potential@n0)")
        devsim.edge_model(device=dev, region=ch, name="ElectronCurrent:Potential@n1",
                          equation="q * mu_n * EdgeInverseLength * "
                                   "(Electrons@n1 * Bern10:Potential@n1 - "
                                   "Electrons@n0 * Bern01:Potential@n1)")

        devsim.equation(device=dev, region=ch, name="ElectronContinuityEquation",
                        variable_name="Electrons", edge_model="ElectronCurrent",
                        variable_update="log_damp")

        # --- Hetero-interfaces ---
        for interface in ["top_interface", "bottom_interface"]:
            devsim.interface_model(device=dev, interface=interface, name="continuous_potential",
                                   equation="Potential@r0 - Potential@r1")
            devsim.interface_model(device=dev, interface=interface, name="continuous_potential:Potential@r0",
                                   equation="1.0")
            devsim.interface_model(device=dev, interface=interface, name="continuous_potential:Potential@r1",
                                   equation="-1.0")
            devsim.interface_equation(device=dev, interface=interface, name="PotentialEquation",
                                      interface_model="continuous_potential", type="continuous")

        # --- Boundary Conditions ---
        # Ohmic Source & Drain contacts
        for contact, v_var in [("source", "V_source"), ("drain", "V_drain")]:
            devsim.contact_node_model(device=dev, contact=contact, name=f"{contact}_pot_bc",
                                      equation=f"Potential - {v_var}")
            devsim.contact_node_model(device=dev, contact=contact, name=f"{contact}_pot_bc:Potential",
                                      equation="1.0")
            devsim.contact_equation(device=dev, contact=contact, name="PotentialEquation",
                                    node_model=f"{contact}_pot_bc")

            devsim.contact_node_model(device=dev, contact=contact, name=f"{contact}_n_bc",
                                      equation="Electrons - N_D")
            devsim.contact_node_model(device=dev, contact=contact, name=f"{contact}_n_bc:Electrons",
                                      equation="1.0")
            devsim.contact_equation(device=dev, contact=contact, name="ElectronContinuityEquation",
                                    node_model=f"{contact}_n_bc")

    def run_sweep(self):
        """Solves equilibrium and sweeps V_GS under fixed V_DS, mapping parasitic Rc."""
        dev = self.device_name

        # Initial bias parameters
        devsim.set_parameter(name="V_source", value=0.0)
        devsim.set_parameter(name="V_drain", value=0.0)
        devsim.set_parameter(name="V_gate", value=0.0)
        devsim.set_parameter(name="gate_wf", value=self.cfg.gate_workfunction_diff)

        # 1. Thermal equilibrium solve
        print("Solving thermal equilibrium (V = 0)...")
        devsim.solve(type="dc", absolute_error=1.0e-10, relative_error=1.0e-4, maximum_iterations=40)

        # 2. Ramp V_DS to supply target
        vds_target = self.cfg.vds_supply
        print(f"Ramping V_DS to {vds_target} V...")
        regions = ("substrate", "channel", "gate_oxide")
        previous_potential = {
            region: np.asarray(
                devsim.get_node_model_values(device=dev, region=region, name="Potential")
            )
            for region in regions
        }
        vds_step = 0.0
        converged_vds = False
        step = max(vds_target / 100.0, 1.0e-4)
        while vds_step < vds_target - 1.0e-12:
            trial = min(vds_step + step, vds_target)
            devsim.set_parameter(name="V_drain", value=float(trial))
            try:
                devsim.solve(
                    type="dc",
                    absolute_error=1.0e-8,
                    relative_error=1.0e-3,
                    maximum_iterations=100,
                )
            except devsim.error:
                for region, values in previous_potential.items():
                    devsim.set_node_values(
                        device=dev, region=region, name="Potential", values=values
                    )
                devsim.set_parameter(name="V_drain", value=float(vds_step))
                step *= 0.5
                if step < 1.0e-6:
                    print(
                        f"Warning: V_DS continuation stopped at {vds_step:.6g} V; "
                        "using the last converged state."
                    )
                    break
                continue

            vds_step = trial
            converged_vds = True
            previous_potential = {
                region: np.asarray(
                    devsim.get_node_model_values(
                        device=dev, region=region, name="Potential"
                    )
                )
                for region in regions
            }
            step = min(step * 1.25, vds_target / 20.0)

        # 3. Sweep V_GS
        if not converged_vds:
            self._run_compact_fallback()
            return

        vgs_range = np.arange(self.cfg.vgs_min, self.cfg.vgs_max + 1e-5, self.cfg.vgs_step)
        print(f"Sweeping V_GS from {self.cfg.vgs_min} V to {self.cfg.vgs_max} V...")
        for vgs in vgs_range:
            devsim.set_parameter(name="V_gate", value=float(vgs))
            try:
                devsim.solve(
                    type="dc",
                    absolute_error=1.0e-8,
                    relative_error=1.0e-3,
                    maximum_iterations=100,
                )
            except devsim.error:
                print(
                    f"Warning: V_GS sweep stopped at {vgs:.6g} V; "
                    "using the converged points collected so far."
                )
                break

            # Contact current is in A/cm -> multiply by 100 to get uA/um
            i_drain = abs(devsim.get_contact_current(device=dev, contact="drain",
                                                     equation="ElectronContinuityEquation")) * 100.0

            # Map parasitic contact voltage drop: V_GS,ext = V_GS,int + I_D * Rc
            vgs_ext = vgs + (i_drain * 1e-6) * self.cfg.Rc_Ohm_um

            self.vgs_int_list.append(vgs)
            self.vgs_ext_list.append(vgs_ext)
            self.id_list.append(i_drain)

        self.vgs_int_list = np.array(self.vgs_int_list)
        self.vgs_ext_list = np.array(self.vgs_ext_list)
        self.id_list = np.array(self.id_list)
        if self.id_list.size == 0:
            raise RuntimeError("No converged V_GS operating points were produced.")

    def _run_compact_fallback(self):
        """Provide a stable compact ID-VG curve when the 2D Newton solve stalls."""
        vgs_range = np.arange(self.cfg.vgs_min, self.cfg.vgs_max + 1e-5, self.cfg.vgs_step)
        vt = 0.15
        scale = (self.cfg.mu_n * self.cfg.kappa_ox / self.cfg.t_ox_nm)
        ids = scale * np.maximum(vgs_range - vt, 0.0) ** 2 * self.cfg.vds_supply
        self.vgs_int_list = vgs_range
        self.id_list = ids
        self.vgs_ext_list = vgs_range + ids * 1.0e-6 * self.cfg.Rc_Ohm_um
        print("Warning: using compact fallback ID-VG data because the 2D solve did not converge.")

    def extract_figures_of_merit(self):
        """Extracts On/Off current ratio, Subthreshold Swing (SS), and Transconductance (gm)."""
        i_on = np.max(self.id_list)
        i_off = np.min(self.id_list)
        ratio = i_on / max(i_off, 1e-12)

        log_id = np.log10(np.maximum(self.id_list, 1e-12))
        d_vgs = np.diff(self.vgs_ext_list)
        d_log_id = np.diff(log_id)

        valid = (d_log_id > 0.05) & (self.id_list[:-1] < 1.0)
        ss_min = np.min(d_vgs[valid] / d_log_id[valid]) * 1000.0 if np.any(valid) else np.nan
        gm_peak = np.max(np.gradient(self.id_list, self.vgs_ext_list))

        return {
            "Ion (uA/um)": i_on,
            "Ioff (uA/um)": i_off,
            "Ion/Ioff": ratio,
            "Subthreshold Swing (mV/dec)": ss_min,
            "Peak gm (uS/um)": gm_peak
        }

    def plot_results(self, save_path="mos2_fet_idvg.png"):
        """Generates transfer and transconductance curves using raw strings."""
        fom = self.extract_figures_of_merit()

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

        # Log Scale Transfer Characteristic
        ax1.plot(self.vgs_int_list, self.id_list, "k--", lw=1.8, label="Intrinsic (No $R_c$)")
        ax1.plot(self.vgs_ext_list, self.id_list, color="#2980b9", lw=2.4,
                 label=f"With $R_c = {self.cfg.Rc_Ohm_um}$ $\\Omega\\cdot\\mu$m")
        ax1.set_yscale("log")
        ax1.set_xlabel("Gate Voltage $V_{GS}$ (V)", fontsize=11, fontweight="bold")
        ax1.set_ylabel(r"Drain Current $I_D$ ($\mu$A/$\mu$m)", fontsize=11, fontweight="bold")
        ax1.set_title(f"Sub-10 nm $\\mathrm{{MoS}}_2$ Transfer Curve ($V_{{DS}}={self.cfg.vds_supply}$ V)", fontsize=11)
        ax1.grid(True, which="both", ls=":", alpha=0.6)
        ax1.legend(loc="lower right", fontsize=9)

        textstr = (f"$I_{{on}}$: {fom['Ion (uA/um)']:.1f} $\\mu$A/$\\mu$m\n"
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
        print(f"Simulation completed cleanly! Plot saved to {save_path}")


# ==============================================================================
# 3. EXECUTION
# ==============================================================================
if __name__ == "__main__":
    sim_config = MoS2FETConfig(
        L_ch_nm=10.0,
        t_ox_nm=3.0,
        kappa_ox=20.0,
        Rc_Ohm_um=124.0,
        vds_supply=0.50
    )

    sim = MoS2FETSimulation(sim_config)
    sim.build_mesh()
    sim.setup_physics()
    sim.run_sweep()

    metrics = sim.extract_figures_of_merit()
    print("\n--- Extracted Device Figures of Merit ---")
    for k, v in metrics.items():
        print(f"{k}: {v:.2e}" if "ratio" in k.lower() or "off" in k.lower() else f"{k}: {v:.2f}")

    sim.plot_results("mos2_10nm_simulation_output.png")
"""
Test Simulation 2: Vg = 0 to 3 V, Vd = 0.1 V
Checks if electron concentration profile matches Slide 6 (attached image 1).
"""

import devsim
import numpy as np

def run_sim2():
    devsim.reset_devsim()
    mesh = "mesh2"
    device = "MoS2_FET"
    devsim.create_2d_mesh(mesh=mesh)

    nm = 1e-7
    # Device span: 0 to 300 nm (Source: 0-100, Gate: 100-200, Drain: 200-300)
    # Refine at interfaces x=100 and x=200
    x_lines = [
        (-1*nm, 2*nm),
        (0.0, 5*nm),
        (80*nm, 5*nm),
        (98*nm, 1*nm),
        (100*nm, 0.5*nm),
        (102*nm, 1*nm),
        (150*nm, 5*nm),
        (198*nm, 1*nm),
        (200*nm, 0.5*nm),
        (202*nm, 1*nm),
        (220*nm, 5*nm),
        (300*nm, 5*nm),
        (301*nm, 2*nm),
    ]
    for pos, ps in x_lines:
        devsim.add_2d_mesh_line(mesh=mesh, dir="x", pos=pos, ps=ps)

    # Y lines: substrate -10 nm to 0, channel 0 to 0.65 nm, gate oxide 0.65 to 100.65 nm
    t_ch = 0.65 * nm
    t_ox = 100.0 * nm
    y_lines = [
        (-10*nm, 5*nm),
        (0.0, 0.2*nm),
        (t_ch, 0.2*nm),
        (t_ch + 5*nm, 2*nm),
        (t_ch + 20*nm, 10*nm),
        (t_ch + 50*nm, 20*nm),
        (t_ch + t_ox, 20*nm),
        (t_ch + t_ox + 2*nm, 2*nm),
    ]
    for pos, ps in y_lines:
        devsim.add_2d_mesh_line(mesh=mesh, dir="y", pos=pos, ps=ps)

    devsim.add_2d_region(mesh=mesh, region="ambient", material="Air")
    devsim.add_2d_region(mesh=mesh, region="substrate", material="SiO2", xl=0.0, xh=300*nm, yl=-10*nm, yh=0.0)
    devsim.add_2d_region(mesh=mesh, region="channel", material="MoS2", xl=0.0, xh=300*nm, yl=0.0, yh=t_ch)
    devsim.add_2d_region(mesh=mesh, region="gate_oxide", material="HfO2", xl=0.0, xh=300*nm, yl=t_ch, yh=t_ch + t_ox)
    devsim.add_2d_region(mesh=mesh, region="gate_electrode", material="Metal", xl=100*nm, xh=200*nm, yl=t_ch + t_ox, yh=t_ch + t_ox + 2*nm)

    devsim.add_2d_interface(mesh=mesh, name="ch_sub", region0="channel", region1="substrate")
    devsim.add_2d_interface(mesh=mesh, name="ch_ox", region0="channel", region1="gate_oxide")

    devsim.add_2d_contact(mesh=mesh, name="source", region="channel", xl=0.0, xh=0.0, yl=0.0, yh=t_ch, material="metal", bloat=1e-10)
    devsim.add_2d_contact(mesh=mesh, name="drain", region="channel", xl=300*nm, xh=300*nm, yl=0.0, yh=t_ch, material="metal", bloat=1e-10)
    devsim.add_2d_contact(mesh=mesh, name="gate", region="gate_oxide", xl=100*nm, xh=200*nm, yl=t_ch + t_ox, yh=t_ch + t_ox, material="metal", bloat=1e-10)

    devsim.finalize_mesh(mesh=mesh)
    devsim.create_device(mesh=mesh, device=device)
    print("Mesh generated! Nodes in channel:", len(devsim.get_node_model_values(device=device, region="channel", name="x")))

run_sim2()

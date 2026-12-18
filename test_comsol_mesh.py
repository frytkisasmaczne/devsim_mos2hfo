"""
Test script for COMSOL MoS2 FET model in DEVSIM
Simulates the exact geometry:
  L_s = 100 nm, L_gate = 100 nm, L_d = 100 nm (total = 300 nm)
  t_ch = 0.65 nm
  t_ox = 100 nm (kappa = 20)
  t_box = 10 nm (kappa = 3.9)
  N_D = 1e19 cm^-3
  mu_n = 30 cm^2/(V*s)
"""

import devsim
import numpy as np

device = "MoS2_COMSOL"
mesh_name = "comsol_mesh"

devsim.create_2d_mesh(mesh=mesh_name)

# x points in cm: 0 to 300 nm
# Source: 0 to 100 nm
# Gate: 100 to 200 nm
# Drain: 200 to 300 nm
nm = 1e-7
x_pts = [0.0, 20*nm, 50*nm, 80*nm, 100*nm, 120*nm, 150*nm, 180*nm, 200*nm, 220*nm, 250*nm, 280*nm, 300*nm]
for x in x_pts:
    devsim.add_2d_mesh_line(mesh=mesh_name, pos=x, ns=5e-7)

# y points: substrate -10 nm to 0, channel 0 to 0.65 nm, oxide 0.65 to 100.65 nm
devsim.add_2d_mesh_line(mesh=mesh_name, pos=-10*nm, ns=5e-7)
devsim.add_2d_mesh_line(mesh=mesh_name, pos=0.0, ns=0.3e-7)
devsim.add_2d_mesh_line(mesh=mesh_name, pos=0.65*nm, ns=0.3e-7)
devsim.add_2d_mesh_line(mesh=mesh_name, pos=100.65*nm, ns=10e-7)

# regions
devsim.add_2d_region(mesh=mesh_name, region="substrate", material="SiO2", xl=0.0, xh=300*nm, yl=-10*nm, yh=0.0)
devsim.add_2d_region(mesh=mesh_name, region="channel", material="MoS2", xl=0.0, xh=300*nm, yl=0.0, yh=0.65*nm)
devsim.add_2d_region(mesh=mesh_name, region="gate_oxide", material="HfO2", xl=100*nm, xh=200*nm, yl=0.65*nm, yh=100.65*nm)

# contacts
devsim.add_2d_contact(mesh=mesh_name, name="source", region="channel", xl=0.0, xh=0.0, yl=0.0, yh=0.65*nm, material="metal")
devsim.add_2d_contact(mesh=mesh_name, name="drain", region="channel", xl=300*nm, xh=300*nm, yl=0.0, yh=0.65*nm, material="metal")
devsim.add_2d_contact(mesh=mesh_name, name="gate", region="gate_oxide", xl=100*nm, xh=200*nm, yl=100.65*nm, yh=100.65*nm, material="metal")

# interfaces
devsim.add_2d_interface(mesh=mesh_name, name="sub_ch", region0="substrate", region1="channel", xl=0.0, xh=300*nm, yl=0.0, yh=0.0)
devsim.add_2d_interface(mesh=mesh_name, name="ch_ox", region0="channel", region1="gate_oxide", xl=100*nm, xh=200*nm, yl=0.65*nm, yh=0.65*nm)

devsim.finalize_mesh(mesh=mesh_name)
devsim.create_device(mesh=mesh_name, device=device)

print("Mesh created successfully!")
print("Regions:", devsim.get_region_list(device=device))
print("Contacts:", devsim.get_contact_list(device=device))

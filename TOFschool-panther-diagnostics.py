# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.7
#   kernelspec:
#     display_name: dt
#     language: python
#     name: dt
# ---

# %%
# Settings for this notebook
import os
os.environ["LC_ALL"] = "C.UTF-8"
os.environ["LANG"] = "C.UTF-8"

# %%
# python tools for this notebook
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from copy import deepcopy

# %%
# The instrument database API + helper functions
from instrumentdatabaseapi import instrumentdatabaseapi as API
from mcstas.psd_tof import PSD_TOF
from mcstas.helper_functions import plot_tof, plot_psd_tof, plot_multi_tof, plot_tof_y, get_time_info
import mcstasscript as ms

import pint
ureg = pint.get_application_registry()

# %%
# temporary directory where simulation results should go
tmpdir = Path(".")
assert tmpdir.is_dir()

# %%
repo = API.Repository(local_repo=".")
saved_instr = repo.load(institute="ILL", instrument="Panther", version="HEAD", simulation_program="mcstas", flavour="quicknosection", dep=False)
saved_instr.settings(ncount=1e7, run_path=tmpdir, mpi=1, seed=4215631554)

saved_instr.set_sample_by_name("vanadium")
saved_instr.sample_shape("cylinder", r=0.01, h=0.04, th=0.001)
saved_instr.sample_holder(None, None)

saved_fullinstr = repo.load(institute="ILL", instrument="Panther", version="HEAD", simulation_program="mcstas", flavour="nosection", dep=False)
saved_fullinstr.settings(ncount=1e8, run_path=tmpdir, mpi=5, seed=4215631554)

saved_fullinstr.set_sample_by_name("vanadium")
saved_fullinstr.sample_shape("cylinder", r=0.01, h=0.04, th=0.001)
saved_fullinstr.sample_holder(None, None)

# %% [markdown]
# # Beam Diagnostics

# %%
instr = deepcopy(saved_fullinstr)
instr.master["energy"]= 19 * ureg.meV
instr.master["chopper_rpm"] = 9000
#instr.master["tdelay"]=1958e-6
#twidth = 0
#instr.master["twidth"]=twidth

# %%
mycalc = instr.calculators["OriginCalc"]
diag = ms.Diagnostics(mycalc)

# %%
diag.settings(ncount=1e6, suppress_output=False, mpi=1)
diag.show_settings()
diag.clear_points()

# %%
for component in diag.instr.component_list:
    if component.component_name in ["Progress_bar", "Arm", "Monochromator_curved"]:
        continue
    if component.component_name in ["Beamstop"]:
        diag.add_point(before=component.name)
        continue
    if component.name in ["VCS", "HCS"]:
        diag.add_point(after=component.name)
        continue
    if component.component_name in [
        "DiskChopper",
        "Slit",
        "FermiChopper",
    ]:
        diag.add_point(before=component.name)
        diag.add_point(after=component.name)
    else:
        # print("#"+component.name+"#")
        diag.add_point(before=component.name)

if mycalc.name == "SampleCalc":
    diag.clear_points()
    diag.add_point(after="Vin")
    diag.add_point(before="sqw")
    diag.add_point(after="Sample_Out")
    diag.add_point(before="after_sample_slit")
    diag.add_point(after="after_sample_slit")

# %%
diag.run()

# %%
diag.clear_views()
diag.add_view("x", bins=50)  # , limits=[-0.04,0.04])
diag.add_view("y", bins=50)  # , same_scale=False, limits=[-0.07,0.07])
# diag.add_view("x","y",bins=[30,30])
diag.add_view("e", same_scale=True)
# diag.add_view("l",same_scale=False)
diag.add_view("t", same_scale=False)
diag.add_view("t", "x", same_scale=False, log=True)
diag.add_view("t", "y", same_scale=False)
diag.add_view("x", "y", same_scale=False, log=True)
# diag.add_view(
#    "dx", "dy", same_scale=False, log=True
# )  # , limits=[-50,-10],left_min=-45,right_lim=-20,bins=100)
# diag.add_view("dx","x",same_scale=False,log=True) #, limits=[-50,-10],left_min=-45,right_lim=-20,bins=100)
# diag.add_view("dx","y",same_scale=False,log=True) #, limits=[-50,-10],left_min=-45,right_lim=-20,bins=100)

diag.add_view("vz", same_scale=True)
print(diag)

# %%
fig = diag.plot()
# %%
fig.savefig(os.path.join("./", "diagnostics.pdf"))

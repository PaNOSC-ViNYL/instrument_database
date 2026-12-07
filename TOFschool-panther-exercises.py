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
# # Effect of the time delay
# The tdelay parameter is automatically calculated if its value is 0.
# The calculation puts the elastic peak position to the time channel indicated by the _elp_ calculator parameter (a low level parameter).

# %% [markdown]
# Try to show the effect of a change in tdelay

# %% solution
instr = deepcopy(saved_instr)
instr.master["energy"]= 19 * ureg.meV
instr.master["chopper_rpm"] = 9000
#instr.master["tdelay"]=1958e-6
twidth = 3333e-6
instr.master["twidth"]=twidth
l_tof_tdelay = []
for tdelay in [0, 1800e-6,2000e-6,2100e-6]:
    instr.master["tdelay"]=tdelay
    instr.run()

    detectors = instr.output.get_data()["data"]
    tof = PSD_TOF.from_detectors(detectors)
    #tdelay, twidth = get_time_info(detectors[0])
    tof.tdelay, tof.twidth = tdelay, twidth
    tof.label = f"tdelay: {tdelay * 1e3} us"
    l_tof_tdelay.append(tof)

# %% solution
plot_multi_tof(l_tof_tdelay);

# %% [markdown]
# # Effect of the twidth (time frame)
# If set to 0, the twidth is automatically calculated based on the rotation speed of the fermi chopper rotation speed.

# %% [markdown]
# Try to show the effect of a change in twidth

# %% solution
del instr

instr = deepcopy(saved_instr)
instr.master["energy"]= 19 * ureg.meV
instr.master["chopper_rpm"] = 9000
instr.master["tdelay"]=1958e-6
twidth = 3333e-6
instr.master["twidth"]=twidth
l_tof_twidth = []
for twidth in [0, 1000e-6,2500e-6,4000e-6]:
    instr.master["twidth"]=twidth
    instr.run()

    detectors = instr.output.get_data()["data"]
    tof = PSD_TOF.from_detectors(detectors)
    #tdelay, twidth = get_time_info(detectors[0])
    tof.tdelay, tof.twidth = tdelay, twidth
    tof.label = f"twidth: {twidth * 1e3} us"
    l_tof_twidth.append(tof)

# %% solution
plot_multi_tof(l_tof_twidth);

# %% [markdown] jp-MarkdownHeadingCollapsed=false
# # Effect of the Fermi Chopper speed

# %%
# What happens if there is a change in the fermi chopper rotation speed?
# Use the full instrument!

# %% solution
instr = deepcopy(saved_fullinstr)
Ei = 19
l_tof_rpm = []
for rpm in [6000, 9000, 12000]:
    instr.master["energy"] = Ei * ureg.meV
    instr.master["chopper_rpm"] = rpm
    instr.run()

    detectors = instr.output.get_data()["data"]
    tof = PSD_TOF.from_detectors(detectors)
    tdelay, twidth = get_time_info(detectors[0])
    tof.tdelay, tof.twidth = tdelay, twidth
    tof.label = f"RPM: {rpm}"
    l_tof_rpm.append(tof)

# %% solution
ti=0.006
tf=0.0067
tdelay=[tof.tdelay for tof in l_tof_rpm]
twidth=[tof.twidth for tof in l_tof_rpm]

plot_multi_tof(
    l_tof_rpm,
    ti=ti,
    tf=tf,
    tdelay=tdelay,
    twidth=twidth,
    save="multi_no_collimator.png",
);

tof = l_tof_rpm[0]
plot_tof_y(
    tof,
    ti=ti,
    tf=tf,
    tdelay=tof.tdelay,
    twidth=tof.twidth,
    save="x_no_collimator.png",
);

# %% [markdown] editable=true slideshow={"slide_type": ""}
# # Effect of the Fermi Chopper speed

# %% solution
instr = deepcopy(saved_fullinstr)
instr.master["tdelay"]=0.005
instr.master["twidth"]=0.003
Ei = 19
l_tof_ratio = []
for ratio in [0.5, 1, 2, 3, 5]:
    instr.master["energy"] = Ei * ureg.meV
    instr.master["chopper_ratio"] = ratio
    instr.run()

    detectors = instr.output.get_data()["data"]
    tof = PSD_TOF.from_detectors(detectors)
    tdelay, twidth = get_time_info(detectors[0])
    tof.tdelay, tof.twidth = tdelay, twidth
    tof.label = f"Ei: {Ei}, ratio: {ratio}"
    l_tof_ratio.append(tof)

# %%
ti=0.006
tf=0.0067

tdelay=[tof.tdelay for tof in l_tof_ratio]
twidth=[tof.twidth for tof in l_tof_ratio]

plot_multi_tof(
    l_tof_ratio,
    ti=ti,
    tf=tf,
    tdelay=tdelay,
    twidth=twidth,
    save="multi_no_collimator.png",
);

tof = l_tof_ratio[0]
plot_tof_y(
    tof,
    ti=ti,
    tf=tf,
    tdelay=tof.tdelay,
    twidth=tof.twidth,
    save="x_no_collimator.png",
);

# %% [markdown]
# # Effect of the incident neutron energy

# %% solution
instr = deepcopy(saved_instr)
ratio = 1.0
l_Ei = [10, 15, 19, 30, 50, 76.11, 90, 130]
l_tof_ei = []
for Ei in l_Ei:
    instr.master["chopper_ratio"] = ratio
    instr.master["energy"] = Ei * ureg.meV
    instr.run()
    print(instr.master)

    detectors = instr.output.get_data()["data"]
    tof = PSD_TOF.from_detectors(detectors)
    tdelay, twidth = get_time_info(detectors[0])
    tof.tdelay, tof.twidth = tdelay, twidth
    tof.label = f"Ei: {Ei}, ratio: {ratio}"
    l_tof_ei.append(tof)

# %%
plot_multi_tof(l_tof_ei);

# %%

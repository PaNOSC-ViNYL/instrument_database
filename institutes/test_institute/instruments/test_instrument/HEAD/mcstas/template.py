"""
 Template instrument description.
 Author: Shervin Nourbakhsh

 INFO:
  -
 TODO:
 - [ ]
"""

# ------------------------------ For McStasscript instruments
import mcstasscript as ms
from mcstasscript.interface import functions
from mcstasscript.interface import instr

# this is needed to get the location of McStas executables and libraries
my_configurator = functions.Configurator()

# ------------------------------ Importing sources
from institutes.ILL.sources.HEAD.mcstas import Gauss as source

# ------------------------------ Mandatory classes to use
from libpyvinyl.Instrument import Instrument
from libpyvinyl.Parameters import Parameter
from mcstas.McStasInstrumentBase import McStasInstrumentBase

# ------------------------------ Extras
import os  # to add the path of custom mcstas components

# for operations
#import math

# list here all the common parts to be imported
from typing import List, Optional, Any

# for unit conversions
import pint

from pint import set_application_registry

ureg = pint.get_application_registry()
# ureg = pint.UnitRegistry()

############## Mandatory method
def get_flavours():
    #return ["None", "nosection", "quick", "quicknosection"]
    return ["None"]

def def_tests(flavour: Optional[str] = None):
    myinstrument = def_instrument(flavour)


############## Mandatory method
def def_instrument(flavour: Optional[str] = None):
    """Function returning the specialized instrument object based on the flavour requested"""
    if flavour not in get_flavours() and flavour != "":
        raise RuntimeError(f"Flavour {flavour} not in the flavour list")

    if flavour in [None, "None", ""]:
        return MyInstrument()
    else:
        raise RuntimeError(f"Flavour {flavour} not implement")


class MyInstrument(McStasInstrumentBase):
    """:class: Instrument class defining the Panther instrument at ILL"""

    # ------------------------------ utility methods made available for the users

    # ------------------------------ Specialized methods required by the Instrument class [mandatory]

    # ------------------------------ Internal methods (not available to users)
    # ------------------------------ The instrument definition goes in the __init__
    def __init__(self, do_section=True):
        """Here the real definition of the instrument is performed"""

        super().__init__("Template", do_section)
        # describe here the instrument

        # ------------------------------------------------------------
        # Start with a first section and declaring its parameters
        mycalculator, Origin = self.add_new_section("OriginCalc")

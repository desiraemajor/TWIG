# -*- coding: utf-8 -*-
"""
Created on Sun Mar 29 17:42:58 2026

@author: desir
"""

import numpy as np
import math

# Get the hipersim Mann model
from hipersim import MannTurbulenceField

def MannBox(dataDict: dict):
    
    # Set up the parameters based on domain and turbine
    alphaeps = 1.0/ (0.688*dataDict["D0"]**(2/3))
    delta_U = 0.02*dataDict["D0"]
    delta_V = dataDict["dY"]
    delta_W = dataDict["dZ"]
    
    # Need custom grid for Mann Box
    Ny = 2**math.ceil(math.log2(dataDict["Ny"]))
    Nz = 2**math.ceil(math.log2(dataDict["Nz"]))

    # Crazy, does run in seconds!
    mtf = MannTurbulenceField.generate(alphaepsilon=alphaeps,
                                       L=dataDict["D0"],
                                       Gamma=0.0,
                                       Nxyz=(dataDict["Nx"],Ny,Nz),
                                       dxyz=(delta_U,delta_V,delta_W),
                                       seed=0,
                                       HighFreqComp=0,
                                       double_xyz=(False, False, False))

    up_WAT, vp_WAT, wp_WAT = mtf.uvw

    # Transpose the output
    dataDict["up_WAT"] = np.moveaxis(up_WAT[:,:dataDict["Ny"],:dataDict["Nz"]], -1, -2)
    dataDict["vp_WAT"] = np.moveaxis(vp_WAT[:,:dataDict["Ny"],:dataDict["Nz"]], -1, -2)
    dataDict["wp_WAT"] = np.moveaxis(wp_WAT[:,:dataDict["Ny"],:dataDict["Nz"]], -1, -2)
    
    return
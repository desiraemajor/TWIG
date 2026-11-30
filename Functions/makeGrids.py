# -*- coding: utf-8 -*-
"""
Created on Sun Mar 29 17:33:16 2026

@author: desir
"""
import numpy as np
import math

def makeGrid(dataDict: dict, cmax: float, hubht: float):
    
    # Grid Extent (Typically defined in rotor diameters)
    GridHeight = hubht + 2.0*(dataDict["D0"]/2)
    GridWidth = 2.0*dataDict["D0"]

    # Low-resolution grid discretization
    # Recommendation is dy = dz ~ maximum chord
    dataDict["dY"] = cmax
    dataDict["dZ"] = cmax
    dataDict["Ny"] = int(np.ceil(GridWidth/dataDict["dY"]))
    dataDict["Nz"] = int(np.ceil(GridHeight/dataDict["dZ"]))
    
    # Get coordinate arrays
    dataDict["x"] = np.array([dataDict["xc"]]) * dataDict["D0"]
    dataDict["y"] = np.arange((-(dataDict["Ny"]-1)*dataDict["dY"])/2, ((dataDict["Ny"])*dataDict["dY"])/2, dataDict["dY"])
    dataDict["z"] = np.arange(0, (dataDict["Nz"]-1)*dataDict["dZ"] + dataDict["dZ"], dataDict["dZ"])
    
    # Make 2D mesh grid
    dataDict["yG"], dataDict["zG"] = np.meshgrid(dataDict["y"],dataDict["z"])
    
    # Set Nx based on number of time steps you want to simulate
    dataDict["Nx"] = 2**math.ceil(math.log2(dataDict["Tsim"]/dataDict["dt"]+1))

    return
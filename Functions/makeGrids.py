# -*- coding: utf-8 -*-
"""
Created on Sun Mar 29 17:33:16 2026

@author: desir
"""
import numpy as np
import math

def makeGrid_Low(dataDict: dict, width: float, height: float, dY_Low: float,
                 dZ_Low: float, zBot: float):
    
    dataDict["x"] = np.array([dataDict["xc"]]) * dataDict["D0"]
    dataDict["y_Low"] = np.arange(-width/2, width/2+dY_Low, dY_Low)
    dataDict["z_Low"] = np.arange(zBot, height + dZ_Low, dZ_Low)
    dataDict["yG_Low"], dataDict["zG_Low"] = np.meshgrid(dataDict["y_Low"],dataDict["z_Low"])
    
    return

def makeGrid_High(dataDict, Ny0: float, Nz0: float):
    
    # Set Nx based on number of time steps you want to simulate
    dataDict["Nx"] = 2**math.ceil(math.log2(6001))
    # Set Ny and Nz based on the high-resolution grid size
    dataDict["Ny"] = 2**math.ceil(math.log2(Ny0))
    dataDict["Nz"] = 2**math.ceil(math.log2(Nz0))

    # Build the final high-resolution grid based on the WAT box
    dataDict["y_High"] = np.arange((-(dataDict["Ny"]-1)*dataDict["dY_High"])/2, (dataDict["Ny"]*dataDict["dY_High"])/2, dataDict["dY_High"])
    dataDict["z_High"] = np.arange(0, (dataDict["Nz"]-1)*dataDict["dZ_High"] + dataDict["dZ_High"], dataDict["dZ_High"])
    dataDict["yG_High"], dataDict["zG_High"] = np.meshgrid(dataDict["y_High"],dataDict["z_High"])
    
    return
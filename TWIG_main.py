# -*- coding: utf-8 -*-
"""
Created on Thu Jun 12 16:33:38 2025

@author: desir
"""

#import sys

import os
import numpy as np
import glob

# Go to the working folder
os.chdir('W:/TWIG_publishable/')

# Other functions
from Functions.makeGrids import makeGrid_Low, makeGrid_High
from Functions.MannBox import MannBox
from Functions.morphing import get_morphed_grid
from Functions.tuningParams import yawTiltParams, DGparams, WATparams
from Functions.utilities import initializeDict
from Functions.wakeCalculation import runWakeLoop

#%% USER INPUT
##############################################################################
# Directories
inputPath = 'TurbSim/'              # Path to pre-generated turbsim inflow
outputPath = 'TurbSim/Wakes/'       # Path to put final wake planes

# Simulation time and time step (in seconds)
Tsim = 600
dt = 0.1

# Ambient Inflow
Umean = 8.0     # Target hub-height mean wind speed
TI0 = 5.0      # Freestream turbulence intensity (as a percent)
shear = 0.15    # Shear exponent
vt = 0.16       # Turbulent viscosity

# Upstream Rotor
turbName = 'IEA 3.4 MW'     # Used in Functions.get_upstream_rotor_CT
D0 = 130
HubHt_us = 110.0
TSR = 8.0
Yaw = 0.0
Tilt = 0.0

# Starting Center point of downstream wake plane (in rotor diameters)
xc = 4.0
yc0 = 0.0
zc0 = HubHt_us

# Grid Extent (Typically defined in rotor diameters)
zBot = 5.0          # Bottom-most point (TurbSim does not like zBot = 0.0)
GridHeight = 245 #HubHt_us + 2.0*(D0/2)
GridWidth = 500 #2.0*D0

# Low-resolution grid (m) - for low-frequency freestream eddies
# Recommendation is dy = dz ~ maximum chord
dY_Low = 5.0
dZ_Low = 5.0
Ny_Low = int(np.ceil(GridWidth/dY_Low))
Nz_Low = int(np.ceil(GridHeight/dZ_Low))


# High-resolution grid (m) - recommendation for WAT
dY_High = 0.02*D0
dZ_High = 0.02*D0
Ny_High = int(np.ceil(GridWidth/dY_High))
Nz_High = int(np.ceil(GridHeight/dZ_High))


# TUNING PARAMETERS FOR WAKE-ADDED TURBULENCE MODEL
##############################################################################
fmin_def = 0.0
Dmin_def = 0.0
Dmax_def = 2.0
e_def = 1.0
kdef0 = 0.8

fmin_grad = 0.0
Dmin_grad = 0.0
Dmax_grad = 12.0
e_grad = 0.65
kgrad0 = 0.4


#%% Make and initialize the dictionary with user-defined parameters
dataDict = initializeDict(Umean, D0, Yaw, Tilt, dt, TI0, xc, yc0, zc0, Ny_Low, Nz_Low,
                          dY_High, dZ_High)

# Low resolution grid
makeGrid_Low(dataDict, GridWidth, GridHeight, dY_Low, dZ_Low, zBot)

# High resolution grid
makeGrid_High(dataDict, Ny_High, Nz_High)

# Get Mann Box for wake-added turbulence (uses hipersim)
MannBox(dataDict)

# Get the morphed grid
get_morphed_grid(dataDict, vt, TSR, shear, turbName)

# Get the wake defelction due to yaw and tilt
yawTiltParams(dataDict)

# Get the generic double-Gaussian tuning parameters
DGparams(dataDict)

# Get the wake-added turbulence scaling factors
WATparams(dataDict, fmin_def, Dmin_def, Dmax_def, e_def, kdef0,
          fmin_grad, Dmin_grad, Dmax_grad, e_grad, kgrad0)


#%% Run the loop to calculate wakes
# Get all the pre-generated turbsim freestream cases
inflow = [os.path.basename(x) for x in glob.glob(inputPath+"*.bts")]

runWakeLoop(dataDict, inflow, inputPath, outputPath)

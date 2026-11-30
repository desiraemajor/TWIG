# -*- coding: utf-8 -*-
"""
Created on Thu Jun 12 16:33:38 2025

@author: desir
"""
# Go to the working folder
import os
os.chdir('W:/TWIG_dev_clean/')

# Genreal modules
import numpy as np
import glob
import random
import matplotlib.pyplot as plt

# TWIG functions
from Functions.makeGrids import makeGrid
from Functions.MannBox import MannBox
from Functions.morphing import get_morphed_grid
from Functions.tuningParams import yawTiltParams, DGparams
from Functions.utilities import initializeDict
from Functions.wakeCalculation import runWakeLoop

# Functions to run TurbSim and OpenFAST
from Functions.runOF import runOF, calcDELs
from Functions.fast_input_file import FASTInputFile
from Functions.runner import run_cmd


#%% USER INPUT
##############################################################################
# Directories
MyDir = os.path.dirname(__file__)
outputPath = os.path.join(MyDir, 'TurbSim/Wakes/')    # Path to put final wake planes

# Simulation time and time step (in seconds)
Tsim = 630
dt = 0.1

# Ambient Inflow
Umean = 8.0     # Target hub-height mean wind speed
TI0 = 8.0      # Freestream turbulence intensity (as a percent)
shear = 0.0    # Shear exponent
vt = 0.16       # Turbulent viscosity

# Generate the random seeds for TurbSim
nseeds = 12         # recommendation for waked DEL convergence
seeds = random.sample(range(0, 1000000), nseeds)

# Upstream Rotor
turbName = 'IEA 3.4 MW'     # Used in Functions.get_upstream_rotor_CT, update if using new turbine
cmax = 5.0                  # maximum blade chord [m]
D0 = 130                    # Rotor diameter [m]
HubHt_us = 110.0            # Rotor hub height [m]
TSR = 8.55                  # Operating tip speed ratio

# Starting Center point of downstream wake plane (in rotor diameters)
xc = 4.0
yc0 = 0.0
zc0 = HubHt_us

# Grid Extent (Typically defined in rotor diameters)
zBot = 5.0          # Bottom-most point (TurbSim does not like zBot = 0.0)

# TUNING PARAMETERS FOR DOUBLE-GAUSSIAN DEFICIT MODEL
##############################################################################
kstar = 0.0135      # Wake expansion parameter
kr = 0.5            # Location of gaussian peaks

# TUNING PARAMETERS FOR WAKE-ADDED TURBULENCE MODEL
##############################################################################
kdef0 = 0.1         # Proportionality constant of wake deficit
kgrad0 = 0.65       # Proportionality constant of wake gradient


#%% Initialization
##############################################################################
# Data directory
dataDict = initializeDict(Umean, D0, dt, TI0, xc, yc0, zc0, Tsim, kstar, kr, kdef0, kgrad0)

# Set up the grid
makeGrid(dataDict, cmax, HubHt_us)

#%% Generate freestream inflow
##############################################################################
inflowPath = 'TurbSim/Inflow/'
template = os.path.join(MyDir, 'TurbSim/TurbSim_template.inp') # Name of TurbSim's input file

GridHeight = dataDict["dZ"]*dataDict["Nz"]
GridWidth = dataDict["dY"]*dataDict["Ny"]

# Set some strings for file writing
if shear == 0.0:
    profile = 'Uniform'
elif shear == 0.15:
    profile = 'LowShear'
else:
    profile = 'HighShear'
        

for seed in seeds:
    # Open a turbsim file for modification
    outname = 'TurbSim_'+str(int(Umean))+'ms_'+str(int(TI0))+'pTI_'+ profile +'_seed'+str(seed)+'.inp'
    filepath = os.path.join(MyDir, inflowPath+outname)
    
    if os.path.exists(filepath) == False:
        print('Generating freestream inflow from TurbSim')
        
        f = FASTInputFile(template)
        
        # Set file options
        #---------Runtime Options-----------------------------------
        f['RandSeed1'] = seed
        
        #--------Turbine/Model Specifications-----------------------
        f['NumGrid_Z'] = dataDict["Nz"]
        f['NumGrid_Y'] = dataDict["Ny"]
        f['TimeStep'] = dt
        f['AnalysisTime'] = dataDict["Tsim"]
        f['UseableTime'] = "ALL"
        f['HubHt'] = zBot + GridHeight - 0.5*(np.min((GridWidth,GridHeight)))
        f['GridHeight'] = GridHeight
        f['GridWidth'] = GridWidth
        
        #--------Meteorological Boundary Conditions-------------------
        f['IECturbc'] = TI0
        f['RefHt'] = HubHt_us
        f['URef'] = Umean
        f['PLExp'] = shear
        
        
        f.write(os.path.join(MyDir, inflowPath+outname))  # Modified file name
        
        #"""Run TurbSim""" (runtime approx. )
        TurbSim_FILE = os.path.join(MyDir, inflowPath+outname)  # Input file
        Turbsim_EXE = os.path.join(MyDir, 'TurbSim/TurbSim_v2.0_x64.exe')  # Change to the path of the TurbSim executable
        run_cmd(TurbSim_FILE, Turbsim_EXE, wait=True, showOutputs=False, showCommand=True)
        
    else:
        print('Freestream already exists')
#%% Get Mann Box for wake-added turbulence (uses hipersim module)
##############################################################################
MannBox(dataDict)


#%% Initialize the double-gaussian model
##############################################################################
# Get the morphed grid
get_morphed_grid(dataDict, vt, TSR, shear, turbName)

# Get the wake defelction due to yaw and tilt
yawTiltParams(dataDict)

# Get the generic double-Gaussian tuning parameters
DGparams(dataDict)

#%% Run the loop to calculate wakes
##############################################################################
# Get all the pre-generated turbsim freestream cases
inflow = [os.path.basename(x) for x in glob.glob(inflowPath+"*.bts")]

ds_global = runWakeLoop(dataDict, seeds, inflow, inflowPath, outputPath, write=True)

#%% Run OpenFAST for waked turbine to calculate DELs
##############################################################################
# Set the openfast model directory and inflow file name
turbineDir = os.path.join(MyDir, 'openfast/IEA-3.4-130-RWT/')
inflow_file_name = 'InflowFile.dat'
fst_name = 'IEA-3.4-130-RWT.fst'

# Path to OpenFAST executable
OpenFAST_EXE = os.path.join(MyDir, 'openfast/bin_Anik/openfast_x64_v353.exe')

# Run openfast for all seeds
runOF(MyDir, outputPath, turbineDir, inflow_file_name, fst_name, OpenFAST_EXE, xc)
    
# Calculate seed-averaged DELs
# Channels: Bld Rt Flap, Bld Rt Edge, Twr FA, Twr SS, and Yaw Br Tor
DELs = calcDELs(turbineDir, dt)

#%% Waked inflow averaging from TWIG
# Velocity
u_tavg = ds_global.u.mean(axis=1)
u_seedAvg = u_tavg.mean(axis=0)
u_vert = u_seedAvg.sel(y=yc0-dataDict["deflect_yaw"], method="nearest")
u_horiz = u_seedAvg.sel(z=zc0, method="nearest")

# Standard deviation (TI)
std_tavg = ds_global.u.std(axis=1)
std_seedAvg = std_tavg.mean(axis=0)
stdU_vert = std_seedAvg.sel(y=yc0-dataDict["deflect_yaw"], method="nearest")
stdU_horiz = std_seedAvg.sel(z=zc0, method="nearest")


# Get rotor- and sector-averages
r =np.sqrt((dataDict["yG"]-yc0) ** 2.0 + (dataDict["zG"]-zc0) ** 2.0)
theta = np.arctan2((dataDict["zG"]-zc0),(dataDict["yG"]-yc0))

U_rtDiskAvg = np.extract(r < D0/2, u_seedAvg).mean()
U_SAQ_right = u_seedAvg.values[(r < D0/2) & (theta <=np.pi/4) & (theta >= -np.pi/4)].mean()
U_SAQ_left = u_seedAvg.values[(r < D0/2) & (theta <= 3*np.pi/4) & (theta >= -3*np.pi/4)].mean()
U_SAQ_top = u_seedAvg.values[(r < D0/2) & (theta <= 3*np.pi/4) & (theta >= np.pi/4)].mean()
U_SAQ_bot = u_seedAvg.values[(r < D0/2) & (theta <= -np.pi/4) & (theta >= -3*np.pi/4)].mean()
TI_rtDiskAvg = np.extract(r < D0/2, std_seedAvg).mean()/U_rtDiskAvg

SAQs = [U_SAQ_left,
           U_SAQ_right,
           U_SAQ_top,
           U_SAQ_bot,
           U_rtDiskAvg,
           TI_rtDiskAvg*100]

#%% Time- and seed-average plots
# =============================================================================
rotor2a = plt.Circle((0,zc0), D0/2, color='white', fill=False)
rotor2b = plt.Circle((0,zc0), D0/2, color='white', fill=False)

# Time-averaged U-velocity and TI
fig, (ax1, ax2) = plt.subplots(1,2, figsize=(12,5), num=4, sharey=True)
ax1.contourf(ds_global.y, ds_global.z, u_seedAvg, vmin=4, vmax=9, levels=10)
ax1.add_patch(rotor2a)
ax1.set_xlabel(r'y [m]',fontsize=14)
ax1.set_ylabel(r'z [m]',fontsize=14)
ax1.set_title('Velocity', fontsize=18)
ax1.set_aspect('equal', adjustable='box')
ax1.set_ylim([20, 178])
ax1.xaxis.set_inverted(True)
norm = plt.Normalize(vmin=4, vmax=9)
sm = plt.cm.ScalarMappable(cmap="viridis", norm=norm)
sm.set_array([])
cbar_ax = fig.add_axes([0.125, 0.05, 0.35 , 0.05])
cbar = fig.colorbar( sm, cax=cbar_ax, location='bottom')
cbar.set_label("u [m/s]",fontsize=14)

ax2.contourf(ds_global.y, ds_global.z, std_seedAvg/u_seedAvg,vmin = 0.1, vmax = 0.3, levels=10)
ax2.add_patch(rotor2b)
ax2.set_xlabel(r'y [m]',fontsize=14)
ax2.set_title('TI', fontsize=18)
ax2.set_aspect('equal', adjustable='box')
ax2.set_ylim([20, 178])
ax2.xaxis.set_inverted(True)
norm = plt.Normalize(vmin=0.1, vmax=0.3)
sm = plt.cm.ScalarMappable(cmap="viridis", norm=norm)
sm.set_array([])
cbar_ax = fig.add_axes([0.55, 0.05, 0.35 , 0.05])
cbar = fig.colorbar( sm, cax=cbar_ax, location='bottom')
cbar.set_label(r'$TI_u$ [-]',fontsize=14)

# Vertical and horizontal line plots of U-velocity
fig, (ax1, ax2) = plt.subplots(1,2, num=7, figsize=(5,4), tight_layout=True)
ax1.plot(1 - u_vert/Umean, ds_global.z/zc0, 'k')
ax1.hlines((zc0+65)/zc0, 0.0, 1.5, colors='k',linestyles='dotted')
ax1.hlines((zc0-65)/zc0, 0.0, 1.5, colors='k',linestyles='dotted')
ax1.set_xlim([0, 0.7])
ax1.set_ylim([0.3, 1.7])
ax1.set_xlabel(r'1 - $u/U_0$')
ax1.set_ylabel(r'z/z$_{hub}$')
ax2.plot(1 - u_horiz/Umean, ds_global.y/D0, 'k')
ax2.hlines(0.5, 0.0, 1.5, colors='k',linestyles='dotted',label='Rotor')
ax2.hlines(-0.5, 0.0, 1.5, colors='k',linestyles='dotted')
ax2.set_xlim([0, 0.7])
ax2.set_ylim([-0.6, 0.6])
ax2.set_xlabel(r'1 - $u/U_0$')
ax2.set_ylabel(r'y/D')
ax2.legend(loc="upper right")

# Vertical and horizontal line plots of streamwise turbulence intensity
fig, (ax1, ax2) = plt.subplots(1,2, num=8, figsize=(5,4), tight_layout=True)
ax1.plot(stdU_vert, ds_global.z/zc0, 'k')
ax1.hlines((zc0+65)/zc0, 0.0, 1.5, colors='k',linestyles='dotted')
ax1.hlines((zc0-65)/zc0, 0.0, 1.5, colors='k',linestyles='dotted')
ax1.set_xlim([0.0, 1.5])
ax1.set_ylim([0.3, 1.7])
ax1.set_xlabel(r'$\sigma_u$')
ax1.set_ylabel(r'z/z$_{hub}$')
ax2.plot(stdU_horiz, ds_global.y/D0, 'k')
ax2.hlines(0.5, 0.0, 1.5, colors='k',linestyles='dotted',label='Rotor')
ax2.hlines(-0.5, 0.0, 1.5, colors='k',linestyles='dotted')
ax2.set_xlim([0.0, 1.5])
ax2.set_ylim([-0.6, 0.6])
ax2.set_xlabel(r'$\sigma_u$')
ax2.set_ylabel(r'y/D')
ax2.legend(loc='upper right')

# Bar Chart of rotor- and sector-averages
x = 0.75*np.arange(len(SAQs))  # the label locations
width = 0.4  # the width of the bars
multiplier = 0.55
offset = width * multiplier

plt.figure(num=9)
plt.bar(x, SAQs, width,color='k')
plt.ylim([0, 20])
plt.xticks(x, ['SA-U Left','SA-U Right','SA-U Top','SA-U Bot','RA-U', r'RA-$TI_u$'])
plt.xlabel("Sector")

# Bar Chart of DELs
x = 1.2*np.arange(len(DELs))  # the label locations
width = 0.4  # the width of the bars
multiplier = 0.55
offset = width * multiplier

plt.figure(num=10)
plt.bar(x-offset, DELs, width,color='k', label='TWIG')
plt.xticks(x, ['RootFlp','RootEdg','TwrFA','TwrSS', 'YawBrTor'])
plt.ylabel('DEL [kN-m]')
plt.legend(loc='upper right')

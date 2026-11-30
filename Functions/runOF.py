# -*- coding: utf-8 -*-
"""
Created on Mon Nov 30 08:53:21 2026

@author: desir
"""
import os
import glob
import shutil
import numpy as np

from Functions.fast_input_file import FASTInputFile
from Functions.fast_output_file import FASTOutputFile
from Functions.runner import run_cmd
from Functions.fatigue import equivalent_load

def runOF(MyDir, TSfolder, turbineDir, inflow_file_name, fst_name, OpenFAST_EXE, xc):
    
    inflow_file = os.path.join(MyDir, turbineDir+'InflowFile.dat') # Name of Inflow wind file
    OpenFAST_FILE = turbineDir+'IEA-3.4-130-RWT.fst'

    allfiles = glob.glob(TSfolder+"*.bts")
    
    for t in range(len(allfiles)):
        # Create new case file
        rootName = fst_name.split('.fst')[0]
        OpenFAST_FILE_new = os.path.join(MyDir, turbineDir + rootName + '_' + str(int(xc)) +'Dwake_case'+str(t+1)+'.fst')
        shutil.copy(OpenFAST_FILE, OpenFAST_FILE_new)
        
        TSfile = allfiles[t]
        
        f = FASTInputFile(inflow_file)
        
        # Set file options
        #---------Runtime Options-----------------------------------
        f['FileName_BTS'] = TSfile
        
        
        f.write(inflow_file)  # Modified file name
        
        #"""Run OpenFAST"""
        run_cmd(OpenFAST_FILE_new, OpenFAST_EXE, wait=True, showOutputs=True, showCommand=True)
        
        # Remove the .fst case file to keep directory clean
        os.remove(OpenFAST_FILE_new)
        
    return

def calcDELs(turbineDir, dt):
    
    resultsWake = glob.glob(turbineDir+"*.out")
    init = int(30/dt)

    # Wohler exponents
    mB = 10 # Blades
    m = 4   # All other components

    Leq_RootFlp = np.empty(len(resultsWake), dtype='float64')
    Leq_RootEdg = np.empty(len(resultsWake), dtype='float64')
    Leq_TwrFA = np.empty(len(resultsWake), dtype='float64')
    Leq_TwrSS = np.empty(len(resultsWake), dtype='float64')
    Leq_YawBrTor = np.empty(len(resultsWake), dtype='float64')

    # Loop through all seeds, calculate DELs and plot checks
    for i, file in enumerate(resultsWake):
        # Read the file and delete the first 30s
        f = FASTOutputFile(file)
        df = f.toDataFrame()
        df = df[init:]
        df['Time_[s]'] = df['Time_[s]'] - 30.0
        
        # Calculate the DELs
        Leq_RootFlp[i] = equivalent_load(df['Time_[s]'], df['RootMyc1_[kN-m]'], m=mB)
        Leq_RootEdg[i] = equivalent_load(df['Time_[s]'], df['RootMxc1_[kN-m]'], m=mB)
        Leq_TwrFA[i] = equivalent_load(df['Time_[s]'], df['TwrBsMyt_[kN-m]'], m=m)
        Leq_TwrSS[i] = equivalent_load(df['Time_[s]'], df['TwrBsMxt_[kN-m]'], m=m)
        Leq_YawBrTor[i] = equivalent_load(df['Time_[s]'], df['TwrBsMzt_[kN-m]'], m=m)
        
    # Get seed-average DELs and plot
    DELs = [Leq_RootFlp.mean(), Leq_RootEdg.mean(), Leq_TwrFA.mean(), Leq_TwrSS.mean(), Leq_YawBrTor.mean()]

        
    return DELs
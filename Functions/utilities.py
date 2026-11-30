# -*- coding: utf-8 -*-
"""
Created on Sun Mar 29 19:23:21 2026

@author: desir
"""
import numpy as np

def initializeDict(Umean: float, D0: float, dt: float, TI: float, xc: float, 
                   yc0: float, zc0: float, Tsim: float, kstar, kr, kdef, kgrad):
    
    # Fill dictionary with constants, grids, time vectors
    dataDict = {
        "D0": D0,
        "Yaw": 0.0,      # hard-coded for now
        "Tilt": 0.0,     # hard-coded for now
        "CT": 0.0,
        "a": 0.0,
        "dt": dt,
        "Tsim": Tsim,
        "TI": TI,
        "Umean": Umean,
        "Vmean": 0.0,
        "Wmean": 0.0,
        "xc": xc,
        "yc0": yc0,
        "zc0": zc0,
        "x": 0.0,
        "Nt": int((Tsim)/dt),
        "Nz": 0,
        "Ny": 0,
        "y": [],
        "z": [],
        "yG": [],
        "zG": [],
        "dY": 0,
        "dZ": 0,
        "r": [],
        "theta": [],
        "mis": 0.0,
        "yCurl0": [],
        "zCurl0": [],
        "kr": kr,
        "x0": 0.0,
        "kstar": kstar, 
        "sigy": 0.0,
        "sigz": 0.0,
        "kdef": kdef,
        "kgrad": kgrad,
        "deflect_tilt": 0.0,
        "deflect_yaw": 0.0,
        "up_WAT": [],
        "vp_WAT": [],
        "wp_WAT": [],
        "UFilt": [],
        "VFilt": [],
        "WFilt": [],
        "Ucorr": [],
        "ymeander": np.empty(shape=(int((Tsim)/dt)), dtype='float'),
        "zmeander": np.empty(shape=(int((Tsim)/dt)), dtype='float'),
        }
    return dataDict
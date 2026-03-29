# -*- coding: utf-8 -*-
"""
Created on Sun Mar 29 19:23:21 2026

@author: desir
"""

def initializeDict(Umean: float, D0: float, Yaw: float, Tilt: float, dt: float,
             TI: float, xc: float, yc0: float, zc0: float, Ny_Low: float,
             Nz_Low: float, dY_High: float, dZ_High: float):
    
    # Fill dictionary with constants, grids, time vectors
    dataDict = {
        "D0": D0,
        "Yaw": Yaw,
        "Tilt": Tilt,
        "CT": 0.0,
        "a": 0.0,
        "dt": dt,
        "TI": TI,
        "Umean": Umean,
        "xc": xc,
        "yc0": yc0,
        "zc0": zc0,
        "x": 0.0,
        "Nz_Low": Nz_Low,
        "Ny_Low": Ny_Low,
        "y_Low": [],
        "z_Low": [],
        "yG_Low": [],
        "zG_Low": [],
        "dY_High": dY_High,
        "dZ_High": dZ_High,
        "Nx": 0.0,
        "Ny": 0.0,
        "Nz": 0.0,
        "y_High": [],
        "z_High": [],
        "yG_High": [],
        "zG_High": [],
        "mis": 0.0,
        "yCurl0": [],
        "zCurl0": [],
        "kr": 0.5,      # hard-coded for now
        "x0": 0.0,
        "kstar": 0.011,  # hard-coded for now
        "sigy": 0.0,
        "sigz": 0.0,
        "kdef": 0.0,
        "kgrad": 0.0,
        "deflect_tilt": 0.0,
        "deflect_yaw": 0.0,
        "up_WAT": [],
        "vp_WAT": [],
        "wp_WAT": [],
        "UFilt": [],
        "VFilt": [],
        "WFilt": [],
        "Ucorr": [],
        }
    return dataDict
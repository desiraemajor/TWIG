# -*- coding: utf-8 -*-
"""
Created on Sun Mar 29 18:09:11 2026

@author: desir
"""
import numpy as np
from Functions.double_gaussian_TI_params import get_DG_params

def yawTiltParams(dataDict: dict):
    # Calculate the Near Wake Displacment
    # Potential Core Length
    u0 = (1 - 0.5*(dataDict["CT"]/(1-dataDict["a"]))) * dataDict["Umean"]           # Streamwise velocity at the outlet of the stream tube  (Tamaro, Eq. 11) [m/s]
    uR = ((1-dataDict["a"])*np.cos(dataDict["mis"])**2) * dataDict["Umean"]       # Normale velocity at the rotor disk: u_R = u_n*cos(mu) (Tamaro, Eq. 5b) [m/s]
    uS = 0.5 * (dataDict["Umean"] + u0)                     # Characteristic velocity of the shear layer (Bastankhah and Porte-Agel) [m/s]
    uE = 0.5 * (dataDict["Umean"] - u0)                     # Characteristic relative velocity of the shear layer (Bastankhah and Porte-Agel) [m/s]
    
    sigZ0   = (0.5 * ( np.sqrt( (uR) / (dataDict["Umean"] + u0) )) )*dataDict["D0"]         # Width of the wake at the end of the potential core 
    sigY0   = sigZ0 * np.cos(dataDict["mis"]) ;                                 # (Bastankhah and Porte-Agel, Eq. 6.9a,b)
    
    alfa    =  1.22*2.32;                                           # Tuning parameters to consider the influence of TI in the variation of 
    beta    = 0.154;                                                # the shear layer width (Bastankhah and Porte-Agel, Eq. 6.14)
    
    x0_PC_D = sigY0 / ( (dataDict["Umean"]/uS)*( alfa*dataDict["TI"]/100 + beta*(uE/dataDict["Umean"]) ) )    # (Normalized) length of the potential core (Bastankhah and Porte-Agel, Eq. 6.14) [D]
    x0_PC   = x0_PC_D / dataDict["D0"]                                                 # Length of the potential core [m]  
    
    # Skew Angle    
    a_VT       = dataDict["a"]*np.cos(np.deg2rad(dataDict["Yaw"]))*np.cos(np.deg2rad(dataDict["Tilt"])) 
    #skew_yaw   = (0.6*(a_VT) + 1)*np.deg2rad(Yaw)
    theta_yaw  = 0.6*(a_VT)*np.deg2rad(dataDict["Yaw"])                         # Skew Angle due to Yaw  (Bastankhah and Porte-Agel, Eq. 6.11) [deg]
    theta_tilt = 0.6*(a_VT)*np.deg2rad(dataDict["Tilt"])                          # Skew Angle due to Tilt (Bastankhah and Porte-Agel, Eq. 6.11) [deg]
    
    #Calculate the initial displacement [m]
    if dataDict["xc"] < x0_PC:
        dataDict["deflect_yaw"]  = dataDict["xc"]*dataDict["D0"]*np.tan(theta_yaw)
        dataDict["deflect_tilt"] = dataDict["xc"]*dataDict["D0"]*np.tan(theta_tilt)
    else:
        dataDict["deflect_yaw"]  = x0_PC*dataDict["D0"]*np.tan(theta_yaw)
        dataDict["deflect_tilt"] = x0_PC*dataDict["D0"]*np.tan(theta_tilt)
        
    return
    
# Get double-gaussian parameters for shape and tuning
def DGparams(dataDict: dict):
    #dataDict["kr"], dataDict["kstar"] = get_DG_params(dataDict["CT"], dataDict["TI"])          # Zengler et al. formulation for TI
    kr, kstar = get_DG_params(dataDict["CT"], dataDict["TI"])          # Zengler et al. formulation for TI
    dataDict["x0"] = 1.103128529641920                      # Tuned parameter from Schreiber et al.
    dataDict["sigy"] = np.cos(np.deg2rad(dataDict["Tilt"]))
    dataDict["sigz"] = np.cos(np.deg2rad(dataDict["Yaw"]))
    
    return

def WATparams(dataDict: dict, fmin_def: float, Dmin_def: float, Dmax_def: float,
              e_def: float, kdef0:float, fmin_grad: float, Dmin_grad: float,
              Dmax_grad: float, e_grad: float, kgrad0: float):
    
    # Calculate the TI shape scaling at desired downstream distance (xc)
    fdef = fmin_def + (1 - fmin_def)*((dataDict["xc"] - Dmin_def)/(Dmax_def - Dmin_def))**e_def
    dataDict["kdef"] = kdef0*fdef
    
    fgrad = fmin_grad + (1 - fmin_grad)*((dataDict["xc"] - Dmin_grad)/(Dmax_grad - Dmin_grad))**e_grad
    dataDict["kgrad"] = kgrad0*fgrad
    
    return
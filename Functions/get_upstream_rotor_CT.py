import numpy as np
from scipy.optimize import fsolve

def get_upstream_rotor_CT(yaw:float, tilt:float, shear:float, TSR:float , turbName:str):
    
    def find_ct(x, *data):
        sigma,cd,cl_alfa,yaw,tilt,shear,cosMu,sinMu,tsr,theta,mu = data
        CD = np.cos(np.deg2rad(tilt))
        CG = np.cos(np.deg2rad(yaw))
        SD = np.sin(np.deg2rad(tilt))
        SG = np.sin(np.deg2rad(yaw))
        a = (1- ((1 + np.sqrt(1 - x - 1/16 * x**2 * sinMu**2)) / (2 * (1 + (1/16) * x * sinMu**2))) )    
        k_1s = -15 * np.pi / 32 * np.tan((mu + np.sin(mu) * (x / 2)) / 2)
        I1 = -(np.pi * cosMu * (tsr - CD * SG * shear)*(a - 1) 
               + (CD * CG * cosMu * k_1s * SD * a * shear * np.pi * (2 * tsr - CD * SG * shear)) / (8 * sinMu)) / (2 * np.pi)
        I2 = (np.pi * sinMu**2 + (np.pi * (CD**2 * CG**2 * SD**2 * shear**2 
                                       + 3 * CD**2 * SG**2 * shear**2 - 8 * CD * tsr * SG * shear 
                                       + 8 * tsr**2)) / 12 ) / (2 * np.pi)
        val = (sigma*(cd+cl_alfa)*I1 - sigma*cl_alfa*theta*I2) - x
        
        return val
    
    if turbName == 'IEA 3.4 MW':
        sigma = 0.0416              # Rotor solidity
        cd = 0.004                  # Average drag coefficient
        cl_alpha = 4.796            # Lift curve slope [1/rad]
        beta = -3.177               # Blade twist [deg]
        theta = np.deg2rad(1.1)     # Blde pitch [rad]
    elif turbName == 'IEA 15 MW':
        sigma = 0.038               # Rotor solidity
        cd = 0.01                   # Average drag coefficient
        cl_alpha = 6.0              # Lift curve slope [1/rad]
        beta = -1.242               # Blade twist [deg]
        theta = np.deg2rad(0.0)     # Blde pitch [rad]

    # For gamma=delta=0 numerical issues arise, so set them to some slightly
    # non-zero value
    if (yaw==0.0 and tilt == 0.0):
        yaw = 1e-6
        
    theta = theta + np.deg2rad(beta)
    mu = np.arccos(np.cos(np.deg2rad(yaw))*np.cos(np.deg2rad(tilt)))
    cosMu = np.cos(mu)
    sinMu = np.sin(mu)

    data = (sigma,cd,cl_alpha,yaw,tilt,shear,cosMu,sinMu,TSR,theta,mu)
    xinit = 0.6
    CT = fsolve(find_ct, xinit,args=data)
    a    = 1 - ((1 + np.sqrt(1 - CT - 1/16 * CT**2 * sinMu**2)) / (2 * (1 + 1/16 * CT * sinMu**2)));
    
    
    return CT,a


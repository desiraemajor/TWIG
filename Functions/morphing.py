import os
import numpy as np
import scipy
from scipy.interpolate import griddata


# Other functions
from Functions.get_upstream_rotor_CT import get_upstream_rotor_CT

def get_morphed_grid(dataDict, vt: float, TSR: float, shear:float, turbName: str):
    """
    Computes velocity deficit at a given downstream distance from a turbine. Includes effects of frestream TI,
    swirl, yaw, and tilt on the deficit.

    :param y: vector of lateral corodinates [m]
    :param z: vector of vertical coordinates [m]
    :param xc: downstream rotor plane [rotor diameters]
    :param yc: lateral coordinate of wake center point [m]
    :param zc: vertical coordinate of wake center point [m]
    :param D0: diameter of upstream rotor disk [m]
    :param Umean: Rotor-averaged velocity [m]
    :param TI0: freestream turbulence intensity [-]
    :param vt: turbulent viscosity [kg/(m*s)]
    :param TSR: upstream rotor tip speed ratio [-]
    :param Yaw: upstream rotor yaw angle [deg]
    :param Tilt: upstream rotor tilt angle [deg]
    :param turbName: upstream turbine type (for CT algorithm)
    
    :return deficit: 2D array of velocity deficit
    """

    # Initialize "second" order parameters based on inputs
    # Actual misalignment angle
    dataDict["mis"]    = np.arccos(np.cos(np.deg2rad(dataDict["Yaw"]))*np.cos(np.deg2rad(dataDict["Tilt"])))

    # Simone method for upstream rotor CT
    dataDict["CT"], dataDict["a"]  = get_upstream_rotor_CT(dataDict["Yaw"],dataDict["Tilt"],shear,TSR,turbName)


    # Make the grid
    #x = np.array([xc]) * D0
    yG, zG = np.meshgrid(dataDict["y"],dataDict["z"])

    nUinfMu = 2+2                                                 # Number of misalignment vortices along diameter, gammast be even
    # Wake Vortex
    X0Wake = np.array([dataDict["yc0"], dataDict["zc0"]]) #-40 to y for yaw
    L0Core    = 0.2                                                # Size of the vortex core (Hub Vortex)
    GammaWake = - dataDict["CT"]*np.pi*dataDict["Umean"]*dataDict["D0"]/(2.0*TSR)         # Strength of the Hub Vortex
    # Counter Rotating Vortices due to Yaw
    L0Core_Yaw  =  np.array([0.5, 0.5])                                       # Size of the vortex core (Yaw)
    Gamma_Yaw   = dataDict["Umean"]*(dataDict["D0"]/2)*dataDict["CT"]*np.sin(np.deg2rad(dataDict["Yaw"]))*(np.cos(np.deg2rad(dataDict["Yaw"])))**2        # Strength of the Vortices due to Yaw
    GammaTop    = - Gamma_Yaw*1.5 
    GammaBottom =   Gamma_Yaw *3.0
    X0Top = np.array([dataDict["yc0"]-40, dataDict["zc0"]+(dataDict["D0"]/2)])  
    X0Bottom = np.array([dataDict["yc0"]-40, dataDict["zc0"]-(dataDict["D0"]/2)])                           # (Y,Z) Position of the center of the Vortices due to Yaw [D]
    # Counter Rotating Vortices due to Tilt
    L0Core_Tilt = np.array([0.3, 0.3])                                        # Size of the vortex core (Tilt)
    Gamma_Tilt  = dataDict["Umean"]*(dataDict["D0"]/2)*dataDict["CT"]*np.sin(np.deg2rad(dataDict["Tilt"]))*(np.cos(np.deg2rad(dataDict["Tilt"])))**2;          # Strength of the Vortices due to Tilt  
    GammaLeft   = - Gamma_Tilt;
    GammaRight  =   Gamma_Tilt;
    X0Left = np.array([dataDict["yc0"] - dataDict["D0"]/2, dataDict["zc0"]]) 
    X0Right = np.array([dataDict["yc0"] + dataDict["D0"]/2, dataDict["zc0"]])                       # (Y,Z) Position of the center of the Vortices due to Tilt [D]
    # Combine these Informations
    nUinf       = 1 + nUinfMu;
    LOcore      = np.array([L0Core, L0Core_Yaw[0], L0Core_Yaw[1], L0Core_Tilt[0], L0Core_Tilt[1]])
    Gamma       = np.array([GammaWake, GammaTop, GammaBottom, GammaLeft, GammaRight])  
    X0          = np.array([X0Wake, X0Top, X0Bottom, X0Left, X0Right])

    
    # Morph elliptical deficit for kidney bean
    tp    = dataDict["xc"]*dataDict["D0"]/(dataDict["Umean"]) 
    aging = 4.0*vt*tp

    # Initialize morphed grid, velocity, and dispalcement arrays
    xCurlA, yCurlA = np.meshgrid(dataDict["y"], dataDict["z"])
    qvY = np.empty(shape=(len(dataDict["z"]), len(dataDict["y"])), dtype='float')
    qvZ = np.empty(shape=(len(dataDict["z"]), len(dataDict["y"])), dtype='float')
    qdY = np.empty(shape=(len(dataDict["z"]), len(dataDict["y"])), dtype='float')
    qdZ = np.empty(shape=(len(dataDict["z"]), len(dataDict["y"])), dtype='float')
    

    for i in range(len(dataDict["z"])):
        for j in range(len(dataDict["y"])):
            # Reset the variables
            Uy = 0.0
            Uz = 0.0
            dispY = 0.0
            dispZ = 0.0  
            for k in range(nUinf):
                # Evaluate the distance of the point to the center of the respective vortex [m]
                dx  = yG[i,j] - X0[k][0]
                dy  = zG[i,j] - X0[k][1]
                r02 = (dx**2 + dy**2)
                # Angular velocity, induced by vortex k
                omega_k   = (Gamma[k] / (2.0 * np.pi * r02))*( 1-np.exp( -r02/((LOcore[k]*dataDict["D0"])**2 + aging) ) )
                # omega = u_phi/r <=> (V,W) = (-sin(phi)u_phi, cos(phi)u_phi)
                uy = -omega_k*dy        # Induced velocity (lateral)  in carthesian COS [m/s]
                uz =  omega_k*dx        # Induced velocity (vertical) in carthesian COS [m/s]
                # Induced velocity by all k vortices 
                Uy = Uy + uy
                Uz = Uz + uz
                # sin and cos of the angular displacement 
                cosp = np.cos(omega_k*tp)
                sinp = np.sin(omega_k*tp)

                #dispY = dispY + (cosp[0]-1.0)*dx - sinp[0]*dy
                #dispZ = dispZ + (cosp[0]-1.0)*dx - sinp[0]*dy
                dispY = dispY + (cosp-1.0)*dx - sinp*dy
                dispZ = dispZ + (cosp-1.0)*dx - sinp*dy
                # Evaluation of the rotation matrix
                #xCurlA[i,j] = xCurlA[i,j] + (cosp[0]-1.0)*dx - sinp[0]*dy
                #yCurlA[i,j] = yCurlA[i,j] + sinp[0]*dx + (cosp[0]-1.0)*dy
                xCurlA[i,j] = xCurlA[i,j] + (cosp-1.0)*dx - sinp*dy
                yCurlA[i,j] = yCurlA[i,j] + sinp*dx + (cosp-1.0)*dy

            #qvY[i,j] = Uy[0]
            #qvZ[i,j] = Uz[0]
            qvY[i,j] = Uy
            qvZ[i,j] = Uz
            
            qdY[i,j] = dispY
            qdZ[i,j] = dispZ
            

    dataDict["yCurl0"] = xCurlA
    dataDict["zCurl0"] = yCurlA
    
    return
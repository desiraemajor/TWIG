# -*- coding: utf-8 -*-
"""
Created on Sun Mar 29 17:21:21 2026

@author: desir
"""
import os
import scipy
import numpy as np
import xarray as xr
from scipy.signal import butter, filtfilt
from scipy.interpolate import griddata
from joblib import Parallel, delayed
from tqdm import tqdm

from Functions.turbsim_file import TurbSimFile
from Functions.DG_deficit_elliptical import get_elliptical_deficit

def wakeCalc(data, ds_global_High, t):
    
    # STEP 1: Get streamwise advection and lateral/vertical meandering
    Uadvect = data["UFilt"][t]*(1-data["a"]/2.0)
    Vmeander = data["VFilt"][t]*np.cos(np.deg2rad(data["Yaw"]))
    Wmeander = data["WFilt"][t]*np.cos(np.deg2rad(data["Tilt"]))
    
    # STEP 2: Move wake center point and morphed grid to downstream location
    ymeander = Vmeander*(data["xc"]*data["D0"]/Uadvect)*0.6
    zmeander = Wmeander*(data["xc"]*data["D0"]/Uadvect)*1.5
    yc = data["yc0"] + ymeander
    zc = data["zc0"] + zmeander
    
    yCurl = data["yCurl0"] + ymeander
    zCurl = data["zCurl0"] + zmeander
    
    # STEP 3: Calculate the elliptical deficit and morph with vortices
    # Calculate
    defEllipse = get_elliptical_deficit(data["x"], data["yG_High"]-data["deflect_yaw"],
                                        data["zG_High"]+data["deflect_tilt"], yc, zc,
                                        data["CT"], data["D0"], data["kr"], data["x0"],
                                        data["kstar"], data["sigy"], data["sigz"], data["a"])
    # Morph
    yM = yCurl.ravel()
    zM = zCurl.ravel()
    U_inp = defEllipse.ravel()
    grid_y = data["yG_High"].ravel()
    grid_z = data["zG_High"].ravel()
    U_carth = griddata(points=(zM,yM),values=U_inp,xi=(grid_z,grid_y),method="linear",fill_value=0.0)
    deficit = U_carth.reshape(yCurl.shape)
    deficit = scipy.ndimage.gaussian_filter(deficit, sigma=2)
    deficit = deficit*data["Ucorr"]
    
    # STEP 4: Get the WAT shape factor based on deficit
    duqs = np.gradient(1-deficit, data["dY_High"], data["dZ_High"])
    k = (data["kdef"])*abs(deficit) + (data["kgrad"]*data["D0"]/2)*(abs(duqs[0]/data["dY_High"]) + abs(duqs[1]/data["dZ_High"]))
    
    # STEP 5: Reassemble wake on high-res grid (no freestream turbulence included)
    ds_global_High.uWake[t,:,:] = - deficit*data["UFilt"][t] + k*ds_global_High.up_WAT[t,:,:]
    ds_global_High.vWake[t,:,:] = k*ds_global_High.vp_WAT[t,:,:]
    ds_global_High.wWake[t,:,:] = k*ds_global_High.wp_WAT[t,:,:]
    
    return

def runWakeLoop(dataDict:dict, files: list, inputPath:str, outputPath:str):
    
    for name in range(len(files[:1])):
        #MyDir = os.path.dirname(__file__)
        ts = TurbSimFile(os.path.join(inputPath, files[name]))  # Output file
        
        # Transpose the y-z coordinates
        ts['u'] = np.moveaxis(ts['u'], -1, -2)
        
        # Get the final useable time
        simTime = ts['t']
        Nt = len(ts['t'])
        
        # Make the global vectors    
        ds_global_Low = xr.Dataset(data_vars=dict(
            u=(["time","z","y"], np.empty(shape=(Nt, dataDict["Nz_Low"], dataDict["Ny_Low"]+1), dtype='float')), 
            v=(["time","z","y"], np.empty(shape=(Nt, dataDict["Nz_Low"], dataDict["Ny_Low"]+1), dtype='float')),
            w=(["time","z","y"], np.empty(shape=(Nt, dataDict["Nz_Low"], dataDict["Ny_Low"]+1), dtype='float')),
            U_fs=(["time","z","y"], ts['u'][0,:Nt,:,:]),
            V_fs=(["time","z","y"], ts['u'][1,:Nt,:,:]),
            W_fs=(["time","z","y"], ts['u'][2,:Nt,:,:]),
           ), 
            coords=dict(
                time=simTime,
                y=("y",-dataDict["y_Low"]),
                z=("z",dataDict["z_Low"]),
                ),
            )
        
        ds_global_High = xr.Dataset(data_vars=dict(
            uWake=(["time","z","y"], np.empty(shape=(Nt, dataDict["Nz"], dataDict["Ny"]), dtype='float')),
            vWake=(["time","z","y"], np.empty(shape=(Nt, dataDict["Nz"], dataDict["Ny"]), dtype='float')),
            wWake=(["time","z","y"], np.empty(shape=(Nt, dataDict["Nz"], dataDict["Ny"]), dtype='float')),
            up_WAT=(["time","z","y"], dataDict["up_WAT"][:Nt,:,:]),
            vp_WAT=(["time","z","y"], dataDict["vp_WAT"][:Nt,:,:]),
            wp_WAT=(["time","z","y"], dataDict["wp_WAT"][:Nt,:,:]),
            
            ), 
            coords=dict(
                y=("y",-dataDict["y_High"]),
                z=("z",dataDict["z_High"]),
                time=simTime,
                ),
            )
        
        # Get the time-averaged inflow to scale deficit
        U_fs_high = ds_global_Low['U_fs'].interp(y=-dataDict["y_High"], z=dataDict["z_High"], method="linear")
        dataDict["Ucorr"] = np.mean(U_fs_high.values,axis=0)/dataDict["Umean"]
        
        # Get the low-frequency meandering fluctuation for U, V, W
        order = 4
        Nyquist = 0.5/dataDict["dt"]
        cutoff = 0.01
        bFilt, aFilt = butter(order, cutoff/Nyquist, btype='low', analog=False)
        
        # Filter hub height wind speed
        u_hubHt = ds_global_Low.U_fs.sel(y=dataDict["yc0"], z=dataDict["zc0"], method="nearest").values
        v_hubHt = ds_global_Low.V_fs.sel(y=dataDict["yc0"], z=dataDict["zc0"], method="nearest").values
        w_hubHt = ds_global_Low.W_fs.sel(y=dataDict["yc0"], z=dataDict["zc0"], method="nearest").values
        dataDict["UFilt"] = filtfilt(bFilt,aFilt,u_hubHt)
        dataDict["VFilt"] = filtfilt(bFilt,aFilt,v_hubHt)
        dataDict["WFilt"] = filtfilt(bFilt,aFilt,w_hubHt)
        
        
        
        # Reassemble the instantaneous velocity field
        Parallel(n_jobs=-1,backend="threading")(delayed(wakeCalc)(dataDict, ds_global_High, t) for t in tqdm(range(Nt), desc="Processing runs",dynamic_ncols=True))
        
          
        # Interpolate the high-resolution grid onto the low-resolution grid
        ds_global_Low['u'] = ds_global_Low['U_fs'] + ds_global_High['uWake'].interp(y=-dataDict["y_Low"], z=dataDict["z_Low"], method="linear")
        ds_global_Low['v'] = ds_global_Low['V_fs'] + ds_global_High['vWake'].interp(y=-dataDict["y_Low"], z=dataDict["z_Low"], method="linear")
        ds_global_Low['w'] = ds_global_Low['W_fs'] + ds_global_High['wWake'].interp(y=-dataDict["y_Low"], z=dataDict["z_Low"], method="linear")
        
        
        # Write wake field out to TurbSim bts file
        outname = files[name].removesuffix('.bts') + '_' + str(int(dataDict["xc"])) + 'Dwake.bts'
        # Open the original turbsim inflow file (same params/dimensions)
        #ts_fs = TurbSimFile(os.path.join(MyDir, freestream[name]))  # Original
        ts_wake = TurbSimFile(os.path.join(inputPath, files[name]))  # One for the wake
        
        # Change u,v,w (transposing back to TS orientation and flipping y-axis to match LES)
        ts_wake['u'][0,:,:,:] = np.fliplr(np.moveaxis(ds_global_Low.u.values, -1,-2))
        ts_wake['u'][1,:,:,:] = np.fliplr(np.moveaxis(ds_global_Low.v.values, -1,-2))
        ts_wake['u'][2,:,:,:] = np.fliplr(np.moveaxis(ds_global_Low.w.values, -1,-2))
        
        ts_wake.write(os.path.join(outputPath, outname))
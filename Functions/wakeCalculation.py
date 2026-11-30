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
from Functions.DG_deficit_elliptical_2Dk import get_elliptical_deficit

def wakeCalc(data, ds_global, seed, t):
    # STEP 1: Get streamwise advection and lateral/vertical meandering
    Uadvect = data["UFilt"][t]*(1-data["a"]/2.0)
    Vmeander = data["VFilt"][t]*np.cos(np.deg2rad(data["Yaw"]))
    Wmeander = data["WFilt"][t]*np.cos(np.deg2rad(data["Tilt"]))
    
    # STEP 2: Move wake center point and morphed grid to downstream location
    data["ymeander"][t] = Vmeander*(data["xc"]*data["D0"]/Uadvect)
    data["zmeander"][t] = Wmeander*(data["xc"]*data["D0"]/Uadvect)
    
    # Add meandering to curled grid    
    yCurl = data["yCurl0"] + data["ymeander"][t]
    zCurl = data["zCurl0"] + data["zmeander"][t]
    
    # STEP 3: Calculate the elliptical deficit and morph with vortices
    # Calculate
    defEllipse = get_elliptical_deficit(data["x"], data["yG"]-data["deflect_yaw"],
                                        data["zG"]+data["deflect_tilt"], data["yc0"], data["zc0"],
                                        data["CT"], data["D0"], data["kr"], data["x0"],
                                        data["kstar"], data["sigy"], data["sigz"], data["a"])
    
    #mean_y_shift = np.asanyarray((data["Vcorr"] - data["Vmean"]) * data["xc"]*data["D0"]/Uadvect).ravel()
    #mean_z_shift = np.asanyarray((data["Wcorr"] - data["Wmean"]) * data["xc"]*data["D0"]/Uadvect).ravel()
    
    # Morph
    yM = yCurl.ravel() #+ mean_y_shift
    zM = zCurl.ravel() #+ mean_z_shift
    #U_inp = defEllipse.values.ravel()  # use this one if I do 2D kstar array
    U_inp = defEllipse.ravel()
    grid_y = data["yG"].ravel()
    grid_z = data["zG"].ravel()
    U_carth = griddata(points=(zM,yM),values=U_inp,xi=(grid_z,grid_y),method="cubic",fill_value=0.0)
    deficit = U_carth.reshape(yCurl.shape)
    #deficit = scipy.ndimage.gaussian_filter(deficit, sigma=2)
    deficit = deficit*(data["Ucorr"]/data["UFilt"][t])
    
    # STEP 4: Get the WAT shape factor based on deficit
    Utemp = ds_global['U_fs'][t,:,:] - data["UFilt"][t]*deficit
    #duqs = np.gradient(1-deficit, data["z"], data["y"])
    #duqs = np.gradient(1-deficit, data["dY"], data["dZ"])
    #k = (data["kdef"])*abs(deficit) + (data["kgrad"]*data["D0"]/2)*(abs(duqs[1]) + abs(duqs[0]))
    
    # Attempt 2
    duqs = np.gradient(Utemp, data["z"], data["y"])
    k = (data["kdef"]/data["UFilt"][t])*abs(Utemp) + (data["kgrad"]*data["D0"]/(2*data["UFilt"][t]))*(abs(duqs[1]) + abs(duqs[0]))
    
    # STEP 5: Reassemble wake on high-res grid (no freestream turbulence included)
    #ds_global.u[seed, t,:,:] = ds_global['U_fs'][t,:,:]*(1.0 - deficit) #+ k*ds_global.up_WAT[t,:,:]
    ds_global.u[seed, t,:,:] = ds_global['U_fs'][t,:,:] - data["UFilt"][t]*deficit + k*ds_global.up_WAT[t,:,:]
    ds_global.v[seed, t,:,:] = ds_global['V_fs'][t,:,:] + k*ds_global.vp_WAT[t,:,:]
    #ds_global.w[seed, t,:,:] = ds_global['W_fs'][t,:,:] + k*ds_global.wp_WAT[t,:,:]
    #ds_global.v[t,:,:] = ds_global['V_fs'][t,:,:] + k*ds_global.vp_WAT[t,:,:]
    ds_global.w[t,:,:] = ds_global['W_fs'][t,:,:] + k*ds_global.wp_WAT[t,:,:]
    
    return

def runWakeLoop(dataDict:dict, seeds, files: list, inputPath:str, outputPath:str, write:bool):
    nSeeds = len(files)
    
    # Make the global vectors    
    ds_global = xr.Dataset(data_vars=dict(
        u=(["seed","time","z","y"], np.empty(shape=(nSeeds,dataDict["Nt"], dataDict["Nz"], dataDict["Ny"]), dtype='float')), 
        v=(["seed","time","z","y"], np.empty(shape=(nSeeds,dataDict["Nt"], dataDict["Nz"], dataDict["Ny"]), dtype='float')),
        #w=(["seed","time","z","y"], np.empty(shape=(nSeeds,dataDict["Nt"], dataDict["Nz"], dataDict["Ny"]), dtype='float')),
        #v=(["time","z","y"], np.empty(shape=(dataDict["Nt"], dataDict["Nz"], dataDict["Ny"]), dtype='float')),
        w=(["time","z","y"], np.empty(shape=(dataDict["Nt"], dataDict["Nz"], dataDict["Ny"]), dtype='float')),
        U_fs=(["time","z","y"], np.empty(shape=(dataDict["Nt"], dataDict["Nz"], dataDict["Ny"]), dtype='float')),
        V_fs=(["time","z","y"], np.empty(shape=(dataDict["Nt"], dataDict["Nz"], dataDict["Ny"]), dtype='float')),
        W_fs=(["time","z","y"], np.empty(shape=(dataDict["Nt"], dataDict["Nz"], dataDict["Ny"]), dtype='float')),
        up_WAT=(["time","z","y"], dataDict["up_WAT"][:dataDict["Nt"],:,:]),
        vp_WAT=(["time","z","y"], dataDict["vp_WAT"][:dataDict["Nt"],:,:]),
        wp_WAT=(["time","z","y"], dataDict["wp_WAT"][:dataDict["Nt"],:,:]),
       ), 
        coords=dict(
            seed = np.arange(0,nSeeds,1),
            time = np.arange(0,dataDict["Tsim"],dataDict["dt"]),
            y=("y",dataDict["y"]),
            z=("z",dataDict["z"]),
            ),
        )
    

    for seed,name in enumerate(files):

        #MyDir = os.path.dirname(__file__)
        #ts = TurbSimFile(os.path.join(inputPath, files[name]))  # Output file
        ts = TurbSimFile(os.path.join(inputPath, name))  # Output file
        
        # Transpose the y-z coordinates
        ts['u'] = np.moveaxis(ts['u'], -1, -2)
        
        ds_global['U_fs'][:,:,:] = ts['u'][0,:dataDict["Nt"],:,:]
        ds_global['V_fs'][:,:,:] = ts['u'][1,:dataDict["Nt"],:,:]
        ds_global['W_fs'][:,:,:] = ts['u'][2,:dataDict["Nt"],:,:]        
        
        # Get the time-averaged inflow to scale deficit
        #U_fs_high = ds_global['U_fs'].interp(y=-dataDict["y_High"], z=dataDict["z_High"], method="linear")
        #dataDict["Ucorr"] = np.mean(ds_global['U_fs'].values,axis=0)/dataDict["Umean"]
        dataDict["Ucorr"] = np.mean(ds_global['U_fs'].values,axis=0)
        dataDict["Vcorr"] = np.mean(ds_global['V_fs'].values,axis=0)
        dataDict["Wcorr"] = np.mean(ds_global['W_fs'].values,axis=0)
        
        # Get the low-frequency meandering fluctuation for U, V, W
        order = 4
        Nyquist = 0.5/dataDict["dt"]
        #cutoff = dataDict["Umean"]/(2*dataDict["D0"])  # desired cutoff frequency of the filter, Hz
        cutoff = 0.01
        bFilt, aFilt = butter(order, cutoff/Nyquist, btype='low', analog=False)
        
        # Filter hub height wind speed
        u_hubHt = ds_global.U_fs.sel(y=dataDict["yc0"], z=dataDict["zc0"], method="nearest").values
        v_hubHt = ds_global.V_fs.sel(y=dataDict["yc0"], z=dataDict["zc0"], method="nearest").values
        w_hubHt = ds_global.W_fs.sel(y=dataDict["yc0"], z=dataDict["zc0"], method="nearest").values
        dataDict["UFilt"] = filtfilt(bFilt,aFilt,u_hubHt)
        dataDict["VFilt"] = filtfilt(bFilt,aFilt,v_hubHt)
        dataDict["WFilt"] = filtfilt(bFilt,aFilt,w_hubHt)
        
        
        # Reassemble the instantaneous velocity field
        Parallel(n_jobs=-1,backend="threading")(delayed(wakeCalc)(dataDict, ds_global, seed, t) for t in tqdm(range(dataDict["Nt"]), desc="Processing runs",dynamic_ncols=True))
        
        
        if write == True:
            # Write wake field out to TurbSim bts file
            #outname = files[name].removesuffix('.bts') + '_' + str(int(dataDict["xc"])) + 'Dwake.bts'
            outname = name.removesuffix('.bts') + '_' + str(int(dataDict["xc"])) + 'Dwake.bts'
            # Open the original turbsim inflow file (same params/dimensions)
            ts_wake = TurbSimFile(os.path.join(inputPath, name))  # One for the wake
            # Change u,v,w (transposing back to TS orientation and flipping y-axis to match LES)
            ts_wake['u'][0,:,:,:] = np.fliplr(np.moveaxis(ds_global.u[seed,:,:,:].values, -1,-2))
            ts_wake['u'][1,:,:,:] = np.fliplr(np.moveaxis(ds_global.v[seed,:,:,:].values, -1,-2))
            #ts_wake['u'][2,:,:,:] = np.fliplr(np.moveaxis(ds_global.w[seed,:,:,:].values, -1,-2))
            #ts_wake['u'][1,:,:,:] = np.fliplr(np.moveaxis(ds_global.v.values, -1,-2))
            ts_wake['u'][2,:,:,:] = np.fliplr(np.moveaxis(ds_global.w.values, -1,-2))
            
            ts_wake.write(os.path.join(outputPath, outname))
        
    return ds_global
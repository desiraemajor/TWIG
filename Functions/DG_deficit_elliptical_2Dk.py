import numpy as np
import math
import warnings
from scipy.optimize import minimize
from scipy import special

def compute_epsilon_Ellipse(D0, CT, r0, sigy, sigz, a):
    """
    Computes epsilon as function of diameter, thrust coefficient and span-wise location of the Gaussian extrema.

    :param d0: rotor diameter [m]
    :param Ct: thrust coefficient [-]
    :param r0: span-wise location of the Gaussian extrema [m]
    :return epsilon: wake expansion at x0 [D]
    """

    if CT != 0.0:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            res = minimize(lambda epsilon: residual_of_mass_flow_def_Ellipse(epsilon, D0, CT, r0, sigy, sigz, a),
                           x0=0.5,
                           method='nelder-mead', options={'xatol': 1e-8, 'disp': False},
                           bounds=[(1E-5, 2.0)])

            epsilon = res.x[0] # [D]
            if not res.success:
                warnings.warn(f"Epsilon could not be found for D0={D0}, CT={CT}, r0={r0})")
                epsilon = np.NaN
    else:
        warnings.warn("Epsilon cannot be computed for CT=0.")
        epsilon = np.NaN

    return epsilon



def residual_of_mass_flow_def_Ellipse(epsilon, D0, CT, r0, sigy, sigz, a):
    """
    Computes the residual between the mass flow deficits from Gaussian wake and Frandsen wake.
    
    Inputs:
      epsilon - wake expansion at x0 [D]
      d0      - rotor diameter [m]
      Ct      - thrust coefficient [-]
      r0      - span-wise location of the Gaussian extrema [m]
    
    Output:
    residual - the residual of mass flow deficits
    """
    
    # Wake expansion at x0 [m]
    sig0 = epsilon * D0
    
    # Compute M, N, and Cm
    M  = fnc_M(sig0, r0)
    N  = fnc_N(sig0, r0)
    Cm = fnc_Cm_Ellipse(M, N, CT, D0, sigy, sigz)
    
    projection = ((1/sigy**2 + 1/sigz**2)*0.5)
    
    # Compute mass flow deficit for double Gaussian wake
    mDot_dg = projection * np.pi * M * Cm                                               # ignoring air density
    misalign = sigy * sigz                                                              # True Misalignment angle (Tamaro, Eq.1)
    # ToDo: why ^2?
    mDot_Tamaro = (np.pi / 8) * (D0**2) * (CT * misalign**2) / (1 - 0.5 * (CT/(1 - a)))  # ignoring air density

    # Compute the residual
    residual = (mDot_dg - mDot_Tamaro)**2;                                        # ignoring air density
    
    return residual



def fnc_M(sig, r0):
    """
    Computes 'M' according to Eqn. 7a
    
    Inputs:
       sig - sigma [m]
       r0 - span-wise location of the Gaussian extrema [m]
    Output:
      M - M [m^2]
    """
    #M = 2 * (sig**2) * np.exp(-(r0**2) / (2 * (sig**2))) + np.sqrt(2 * np.pi) * r0 * sig * math.erf(r0 / (sig * np.sqrt(2)))
    M = 2 * (sig**2) * np.exp(-(r0**2) / (2 * (sig**2))) + np.sqrt(2 * np.pi) * r0 * sig * special.erf(r0 / (sig * np.sqrt(2)))

    return M



def fnc_N(sig, r0):
    """
    Computes 'N' according to Eqn. 7b
     
    Inputs:
      sig - sigma [m]
      r0 - span-wise location of the Gaussian extrema [m]
    Output:
      N - N [m^2]
    """
    #N = (sig**2) * np.exp(-(r0**2) / (sig**2)) + (1 / 2) * np.sqrt(np.pi) * r0 * sig * math.erf(r0 / sig)
    N = (sig**2) * np.exp(-(r0**2) / (sig**2)) + (1 / 2) * np.sqrt(np.pi) * r0 * sig * special.erf(r0 / sig)
    
    return N



def fnc_Cm_Ellipse(M, N, CT, D0, sigy, sigz):
    """
    Computes amplitude 'Cm' according to Eqn. 8 (only C-minus, Cm, is computed)
     
    Inputs:
      M - M [m^2]
      N - N [m^2]
      Ct - thrust coefficient [-]
      d0 - rotor diameter [m]
    Output:
      Cm - amplitude [-]
    """
    
    misalign   = sigy*sigz
    projection = (1/sigy**2 + 1/sigz**2);
    below_sqrt = (M**2) - (N * CT * misalign * (D0**2)) / projection
    Cm = (M - np.sqrt(below_sqrt)) / (2.0 * N)
    
    return Cm



def get_elliptical_deficit(x: float, y: np.array, z: np.array, yc: float, zc: float,
                            CT: float, D0: float, kr: float, x0: float, kstar: np.array, sigy: float, sigz: float, a: float):
    """
    Computes the double Gaussian wake deficit at given locations.
    Inputs:
      x, y, z           - downstream locations to be evaluated [m]
      yc, zc            - centerpoint of meandering wake [m]
      Ct                - thrust coefficient [-]
      d0                - rotor diameter [m]
      kr                - wake parameter, position of the Gaussian extrema (0: wake center, 1: blade tip) [-]
      x0                - wake parameter, position stream tube outlet [D]
      kstar             - wake parameter, slope of wake expansion [-]
      recompute_epsilon - flag, whether epsilon shall be computed on-the-fly (true) or a predefined function shall be evaluated (false)
      fcn_epsilon       - precomputed epsilon function with parameters Ct [-] and kr [D], only used if recompute_epsilon=false
    
    Output:
      deficit - wake deficit at each location x, y, z (wake velocity = free-stream velocity v * (1 - deficit)) [-]
    """
    # r0, span-wise location of the Gaussian extrema
    r0_D = kr / 2           # [D]
    r0 = r0_D * D0          # [m]
    
    epsilon = compute_epsilon_Ellipse(D0, CT, r0, sigy, sigz, a)    # [D]
    
    # sig, wake expansion
    sig = kstar * (x - x0 * D0) + epsilon * D0;                     # [m] (MISSING aplha_epsilon term here)

    # Compute M, N, Cm
    M = fnc_M(sig, r0);
    N = fnc_N(sig, r0);
    
    misalign   = sigy*sigz
    projection = (1/sigy**2 + 1/sigz**2);
    below_sqrt = (M**2) - (N * CT * misalign * (D0**2)) / projection
    Cm = (M - np.sqrt(below_sqrt)) / (2.0 * N)
    #Cm = fnc_Cm_Ellipse(M, N, CT, D0, sigy,sigz);
    
    # Get the polar coordinates
    r = np.sqrt((y - yc) ** 2 + (z - zc) ** 2)
    phi = np.arctan2((z - zc), (y - yc))
    #phi = np.arcsin((y - yc)/r)
    # Apply elliptical transformation
    r = r / np.sqrt((np.cos(phi) ** 2 / sigy ** 2) + (np.sin(phi) ** 2 / sigz ** 2))
    # Compute the deficit
    deficit = 0.5 * Cm * ( np.exp(-((r + r0) ** 2) / (2 * sig ** 2)) +  
                          np.exp(-((r - r0) ** 2) / (2 * sig ** 2)))
    
    return deficit
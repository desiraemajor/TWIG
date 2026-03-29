import numpy as np

def get_DG_params(CT:float, TI:float):
    
    # Parameters (Zengler et al.,Table 3)
    k1 = 0.073;
    k2 = 0;
    k3 = 0.585; 
    
    a1 = -1.90;
    b1 = 2.59;
    
    # Define functions (Zengler, Eq.7,8)
    # Info: The data-fit for eps, (Zengler, Eq.10) is derived neglecting
    # misalignment and can't be used for that reason. Epsilon is calculated
    # within the dg function.
    r0    = 2*(0.25 + 0.25 * np.tanh(a1 + b1 * CT));        # Info: dG model takes d0=2*r0 as an Input
    kstar = k1 * CT**k2 * (TI/100)**k3;
    
    return r0,kstar


# TWIG: Turbulent Wake Inflow Generator

TWIG is a 2-D dynamic wake meandering (DWM) model for the efficient generation of TurbSim-format time series of turbine wakes at any desired downstream distance for use in extensive waked-turbine load studies using aeroelastic codes, such as OpenFAST.

This code requires hipersim to generate the Mann box for the wake-added turbulence module. Additional information about using and compiling hipersim for python can be found at https://hipersim.pages.windenergy.dtu.dk/hipersim/.

Additionally, this code requires TurbSim to generate the freestream inflow. To download the TurbSim stand-alone executable, please visit https://www.nlr.gov/wind/nwtc/turbsim. An example TurbSim template file for editing is already included in the TurbSim folder.

Methodology details and verification of this code are published in:
D Major _et al._ 2026 _J. Phys.: Conf. Ser._, **3224** 032101.

Development of this code has been partially supported by the MERIDIONAL project, which receives funding from the European Union’s Horizon Europe Programme under the grant agreement No. 101084216, and the NearWake project, which receives funding from the German Federal Ministry for Economic Affairs and Climate Action (BMWK) under agreement number FKZ:03EE3097E.

'''
Python3 script, modified from pre_posterior_i.py of
run_Event01_one_rotated_rectangular_source_i, 03/12/2026

Build the posterior function of a single rotated rectangular source from
InSAR data, GNSS data and leveling data: the fault plane is a rectangle
whose long side forms an angle theta (-90 to 90 deg) with the strike
direction on the fault plane, and the long side = short side + delta
(delta >= 0, so the long side is never shorter than the short side).

Difference from run_Event01_one_rotated_rectangular_source_i: data point
positions are given in UTM coordinates (easting/northing in km) instead of
WGS84 longitude/latitude, following the data format and usage of
run_simulatedEQ_a_rhombus_source_synthetic_case0708. The fault center
parameters are x_east/y_north in km (UTM) and no lon/lat -> UTM conversion
is performed inside the posterior function.

The physics (Green's function settings) is identical to
run_Event01_one_rotated_rectangular_source_i; the posterior function
posterior_single_rotated_rectangular_source (UTM coordinate version) is
defined in the shared source code file rotated_rectangular_source.py (it
reuses the rectangular Green's functions of foward_model.py and the helpers
of posteriors.py).
'''

import os

# Helper functions imported from the GeoFME source code (available through
# the python_path set in Bayesian_inversion_main.py)
from rotated_rectangular_source import posterior_single_rotated_rectangular_source


########--------------------set project---------------------########

home = os.getcwd()  # directory we are running in
Mw_prior = 6.5      # moment magnitude prior


######---------------------set observations--------------------#######
# Data types to use and their filenames (set to None if a data type is unused)
# InSAR data    format: column1(x[km])  column2(y[km]) column3(z[km]) column4(east vector) column5(north vector) column6(up vector) column7(los disp.[m])
# GNSS  data    format: column1(x[km])  column2(y[km]) column3(z[km]) column4(east disp.[m]) column5(north disp.[m]) column6(up [m])
# Leveling data format: column1(x[km])  column2(y[km]) column3(z[km]) column4(up disp.[m])
# x/y are UTM coordinates in km (zone 43S, determined from the mean
# coordinate of all data points; converted from the lon/lat data files of
# run_Event01_one_rotated_rectangular_source_i by convert_data_to_UTM.py)

insar_data = ['A_insar_data_rotated.txt','D_insar_data_rotated.txt']
gnss_data  = ['GNSS_data_rotated.txt']
level_data = None
data_use = [insar_data,gnss_data,level_data]

# Covariance matrices of the observations (N x N matrices in .npy format,
# e.g. ['Cov_ASC.npy','Cov_DESC.npy']; None uses a diagonal noise model with
# the sigma hyperparameters, as in the paper's rotated-rectangular runs)
insar_data_cov = None
gnss_data_cov  = None
level_data_cov = None
data_cov = [insar_data_cov,gnss_data_cov,level_data_cov]


######---------------------set Green's function parameters--------------------#######
green_flag = 1  # 1: cutde, Green's function of a triangular dislocation in
                #    an elastic half-space
                # 2: Green's function store in a layered velocity model (Pyrocko)
nu = 0.25       # Poisson's ratio controlling the elasticity

green_store = None
store_id    = None
velo_file   = None
# velo_file   = 'template_velo.txt'  # velocity structure used to compute the shear modulus at
                                    # depth and then the moment of each patch; must be consistent
                                    # with the velocity model used to build the GF store
                                    # format: Depth(km) p-wave-velocity(km/s) s-wave-velocity(km/s) Qp Qs


########---------design the posterior function of a rotated rectangular plane----########
# Parameter order: x_east[km] y_north[km] Depth[km] Strike[deg] Dip[deg]
# Length_short[km] delta[km] theta[deg] Rake[deg] Slip[m] Sigma1 Sigma2 ...
# The posterior function is defined in the shared source code file
# rotated_rectangular_source.py and imported at the top of this script.

def post (x):
    return posterior_single_rotated_rectangular_source(x, home, data_use, data_cov, Mw_prior, green_flag, green_store, store_id, nu, velo_file)


########---------------------------------end of code------------------------------########

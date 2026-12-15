'''
Python3 script, initiated by Guoguang Wei, 17/11/2023

Build the posterior function of a single rectangular source from InSAR,
GNSS and leveling data. Default coordinate system: UTM.
'''

import os
import numpy as np
from posteriors import posterior_single_rectangular_source


########--------------------set project---------------------########

home = os.getcwd()  # directory we are running in
Mw_prior = 6.5      # moment magnitude prior


######---------------------set observations--------------------#######
# Data types to use and their filenames (set to None if a data type is unused)
# InSAR data    format: column1(x[km])  column2(y[km]) column3(z[km]) column4(east vector)  column5(north vector)  column6(up vector) column7(los disp.[m])
# GNSS  data    format: column1(x[km])  column2(y[km]) column3(z[km]) column4(east disp.[m]) column5(north disp.[m]) column6(up [m])
# Leveling data format: column1(x[km])  column2(y[km]) column3(z[km]) column4(up disp.[m])

insar_data = ['A_insar_data_rotated.txt','D_insar_data_rotated.txt']
gnss_data  = ['GNSS_data_rotated.txt']
level_data = None
data_use = [insar_data,gnss_data,level_data]

# Covariance matrices of the observations (N x N matrices in .npy format,
# read quickly at runtime; set to None to use a diagonal noise model)
insar_data_cov = ['Cov_ASC.npy','Cov_DESC.npy']
gnss_data_cov  = ['Cov_GPS.npy']
level_data_cov = None
data_cov = [insar_data_cov,gnss_data_cov,level_data_cov]

######---------------------set Green's function parameters--------------------#######
green_flag = 1  # 1: cutde, Green's function of a triangular dislocation in
                #    an elastic half-space
                # 2: Green's function store in a layered velocity model (Pyrocko)
nu = 0.25       # Poisson's ratio controlling the elasticity

green_store = '/Users/weiguoguang/Desktop/GeoBIT_v1/green_store/maduo_gf'  # used only for green_flag = 2
store_id    = 'maduo_gf'
velo_file   = None
# velo_file   = 'template_velo.txt'  # velocity structure used to compute the shear modulus at
                                    # depth and then the moment of each patch; must be consistent
                                    # with the velocity model used to build the GF store
                                    # format: Depth(km) p-wave-velocity(km/s) s-wave-velocity(km/s) Qp Qs

########---------design the posterior function of a rectangular source----########
# Parameter order: X[km] Y[km] Depth[km] Strike[deg] Dip[deg] Length[km]
# Width[km] Rake[deg] Slip[m] Sigma1 Sigma2 ...
def post (x):
    return posterior_single_rectangular_source(x,home,data_use,data_cov,Mw_prior,green_flag,green_store,store_id,nu,velo_file)

########---------------------------------end of code------------------------------########

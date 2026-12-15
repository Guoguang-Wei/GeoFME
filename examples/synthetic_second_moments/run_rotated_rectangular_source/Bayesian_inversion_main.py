'''
Python3 script

Call the posterior function and start sampling for the Event01
earthquake: one ROTATED rectangular source and two InSAR datasets
(AT27 + DT107), with data point positions given in UTM coordinates
(easting/northing in km) instead of WGS84 longitude/latitude.

New inversion method: the fault plane is still a rectangle, but the
rectangle can be rotated within the fault plane. Compared with
run_Event01_one_rectangular_source_i, the length/width parameters are
replaced by
- length_short [km]: length of the short side,
- delta [km]: non-negative difference between the long and short sides,
  long side = length_short + delta (the long side is never shorter than
  the short side),
- theta [deg]: angle from the strike direction to the long-side
  direction on the fault plane, measured counter-clockwise as viewed
  from the hanging wall toward the footwall, in [-90, 90].

Difference from run_Event01_one_rotated_rectangular_source_i: data point
positions and the fault center parameters x_east/y_north are given in UTM
coordinates (km) directly, following the data format and usage of
run_simulatedEQ_a_rhombus_source_synthetic_case0708. No lon/lat -> UTM
conversion is performed inside the posterior function.

This script has the same layout as Bayesian_inversion_main_i.py of
run_Event01_one_rotated_rectangular_source_i: all settings are made in the
"set parameters" section below, and the SMC sampling framework is
encapsulated in run_smc.py of the shared source code. The posterior
function posterior_single_rotated_rectangular_source (UTM version) is
defined in the shared source code file rotated_rectangular_source.py.
'''

#python3 script

import os
import sys
import numpy as np
import time
# --- prevent CPU oversubscription (cutde links libgomp, numpy uses OpenBLAS):
# force 1 thread per worker, joblib handles the parallelism
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
os.environ['NUMEXPR_NUM_THREADS'] = '1'


########--------------------set parameters---------------------########
# Path to the GeoFME source code, resolved relative to this file so the
# example is self-contained.
python_path = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'geofme'))
sys.path.insert(0, python_path)

from pre_posterior import post, data_use

#centroid location and half-size of the fault center search range
#x_east/y_north are UTM coordinates in km (zone 43S, determined from the
#mean data coordinate); the centroid is the lon/lat of
#run_Event01_one_rotated_rectangular_source_i (74.241 E, 39.198 N)
#converted to UTM, see convert_data_to_UTM.py
cent_x_east  = 0
cent_y_north = 0

#dx_km/dy_km are the half-sizes of the search range in km (same +/-20 km
#as the +/-20 km converted to degrees in
#run_Event01_one_rotated_rectangular_source_i)
dx_km = 20
dy_km = 20
x_east_min  = cent_x_east  - dx_km
x_east_max  = cent_x_east  + dx_km
y_north_min = cent_y_north - dy_km
y_north_max = cent_y_north + dy_km

#for a rotated rectangular fault plane, the parameter list is as follows:
#x_east y_north centri_depth strike dip length_short delta theta rake slip sigma-data1 sigma-data2 sigma-data3....
#x_east and y_north are in km (UTM)
#length_short is the short side of the rectangle; the long side has length
#length_short + delta (delta >= 0); theta is the angle from the strike
#direction to the long-side direction on the fault plane, in [-90, 90]
#bound of each source parameter as [min, max]
bounds = [
    [x_east_min,  x_east_max],   # x_east [km, UTM]
    [y_north_min, y_north_max],  # y_north [km, UTM]
    [1, 20],                   # centri_depth [km]
    [0, 359],                    # strike [deg]
    [1, 90],                     # dip [deg]
    [0.5, 30.0],                 # length_short [km]
    [0.0, 30.0],                 # delta [km], long side = short side + delta
    [-90, 90],                   # theta [deg]
    [-179, 180],                    # rake [deg]
    [0.1, 4.0],                  # slip [m]
]
#lower and upper bound
par_LB = np.array([b[0] for b in bounds])
par_UB = np.array([b[1] for b in bounds])

#sigma parameters, one for each dataset
#the number of datasets is counted automatically from the data settings
#in pre_posterior.py
numdataset = sum(len(data_list) for data_list in data_use if data_list is not None)
sigma_min = -5 #in logarithmic space. The actual sigma = 10**sigma_min
sigma_max =  5
for i in range(numdataset):
    par_LB = np.append(par_LB, sigma_min)
    par_UB = np.append(par_UB, sigma_max)

# Sampling settings
sm_save_path = 'sample1'  # directory for the sampling result
num_chains = 1000  # number of posterior samples; one sample per Markov chain
num_steps  = 100   # number of MCMC steps per chain
num_cpu    = 8     # number of CPU workers; num_chains/num_cpu must be integer
                   # (set to the cores available on your machine; the paper's runs used 200)


########--------------------test posterior function computing--------------------########

#count the data points of each dataset automatically
for data_list in data_use:
    if data_list is not None:
        for fname in data_list:
            print('%s: %d data points' % (fname, np.genfromtxt(fname, usecols=0).size))

#test source model 1: theta = 0 and delta = 20 -> the rectangle is
#NOT rotated, the long side (30 km) is along strike and the short side
#(10 km) is along dip, identical to the x0 model (length 30 km, width
#10 km) of run_Event01_one_rectangular_source_i and of
#run_Event01_one_rotated_rectangular_source_i, so the posterior value
#below should equal the one printed by those original scripts
#x0[10:] are the sigma parameters (default 0 -> sigma = 1)
#            x_east y_north depth strike dip  short delta theta rake slip
x0 = np.full_like(par_LB, 0)
x0[:10] = [434.460038, 4339.023595, 10, 105, 77, 10, 20, 0, -174, 2]
x0[10:] = -1.0    #sigma parameters in log10 space (sigma = 0.1)

#test source model 2: same fault but rotated, theta = 30 deg (the long
#side is rotated 30 deg counter-clockwise from strike on the fault plane,
#as viewed from the hanging wall), delta = 10 -> long side = 20 km
x0_rot = x0.copy()
x0_rot[6] = 10
x0_rot[7] = 30

t1 = time.time()
y = post(x0)
print("sample taken(s): {}".format(time.time() - t1))

t1 = time.time()
y = post(x0)
print('x0 (theta = 0):', y)
print("sample taken(s): {}".format(time.time() - t1))

t1 = time.time()
y_rot = post(x0_rot)
print('x0_rot (theta = 30):', y_rot)
print("sample taken(s): {}".format(time.time() - t1))

########--------------------start sampling--------------------########

#copy pre_posterior.py into the python path as post_fun.py (used in the
#parallel computing) and start the SMC sampling, see run_smc.py
from run_smc import run_smc
final = run_smc(post, par_LB, par_UB, sm_save_path, num_chains, num_steps, num_cpu, python_path, post_script='pre_posterior.py')


########---------------------------------end of code------------------------------########

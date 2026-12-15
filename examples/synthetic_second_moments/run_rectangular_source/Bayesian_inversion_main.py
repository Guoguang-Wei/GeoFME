'''
Python3 script, initiated by Guoguang Wei, 05/12/2023

Call the posterior function and start the SMC sampling for a single
rectangular dislocation source (synthetic second-moment scenarios).
'''

import os
import sys
import numpy as np
import time

# Path to the GeoFME source code, resolved relative to this file so the
# example is self-contained.
python_path = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'geofme'))
sys.path.insert(0, python_path)

from pre_posterior import post


########--------------------set parameter bounds---------------------########

# For a rectangular fault plane the parameter list is:
# x_east  y_north  centri_depth  strike  dip  length  width  rake  slip
# sigma-data1 sigma-data2 sigma-data3 ...
# The number of sigma parameters equals the number of datasets.

# Search ranges around the approximate source location
x_east_min  = -20
x_east_max  =  20

y_north_min = -20
y_north_max =  20

depth_cen_min = 2
depth_cen_max = 20

strike_min    = 0
strike_max    = 359

dip_min       = 1
dip_max       = 90

length_min    = 1
length_max    = 30

width_min     = 1
width_max     = 30

rake_min = 90-30
rake_max = 90+30

slip_min = 0.1
slip_max = 4

numdataset = 3  # number of datasets
sigma_min = -5  # log10 space; the actual sigma = 10**sigma_min
sigma_max =  5

# Lower and upper bounds
par_LB = np.array([x_east_min, y_north_min,  depth_cen_min, strike_min, dip_min, length_min, width_min, rake_min, slip_min])
par_UB = np.array([x_east_max, y_north_max,  depth_cen_max, strike_max, dip_max, length_max, width_max, rake_max, slip_max])
# Append the sigma settings (one per dataset)
for i in range(numdataset):
    par_LB = np.append(par_LB,sigma_min)
    par_UB = np.append(par_UB,sigma_max)


########--------------------test the posterior function--------------------########

# Test model (illustrative values only; the posterior function is evaluated
# once as a smoke test before the sampling starts)
x0 = np.full_like(par_LB,0)
x0[0] = 7.3  #X
x0[1] = 23.4 #Y
x0[2] = 9.3  #depth
x0[3] =  -321.6000 #strike
x0[4] = 90.0 #dip
x0[5] = 10.0 #length
x0[6] =  9.7 #width
x0[7] = 14.8 #rake
x0[8] =  4.6 #slip

t1 = time.time()
y = post(x0)
print("sample taken(s): {}".format(time.time() - t1))

t1 = time.time()
y = post(x0)
print(y)
print("sample taken(s): {}".format(time.time() - t1))


########--------------------start sampling--------------------########

# Sampling settings
sm_save_path = 'sample1'  # directory for the sampling result
                          # (the paper's runs saved one directory per scenario,
                          #  e.g. sample_scenario_04_th67p5_v2)
num_chains = 1000  # number of posterior samples; one sample per Markov chain
num_steps  = 100   # number of MCMC steps per chain
num_cpu    = 8     # number of CPU workers; num_chains/num_cpu must be integer
                   # (set to the cores available on your machine; the paper's runs used 500)

# Copy pre_posterior.py into the source path as post_fun.py, which is used
# in the parallel computing.
desired_path_file = python_path+'/post_fun.py'
if os.path.exists(desired_path_file):
    os.remove(desired_path_file)

cmd = 'cp -f ' + 'pre_posterior.py' + ' ' + desired_path_file
print('copy script to desired path:')
print(cmd)
os.system(cmd)


from collections import namedtuple
from SMC_mpi import SMC_samples

pdf = post
NT1 = namedtuple('NT1', 'N Neff target LB UB numcpu sm_save_path')
opt = NT1(num_chains, num_steps, pdf, par_LB, par_UB,num_cpu,sm_save_path)
if not os.path.exists(sm_save_path):
    os.system('mkdir '+ sm_save_path)

NT2 = namedtuple('NT2', 'allsamples postval beta stage covsmpl resmpl')
samples = NT2(None, None, None, None, None, None)

# Run the SMC sampling
final = SMC_samples(opt,samples, NT1, NT2)

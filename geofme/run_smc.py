'''
run the SMC sampling framework

the calling script (e.g. Bayesian_inversion_main_i.py) sets all parameters
and the posterior function, then calls run_smc(). This module copies the
posterior script into the source code path as post_fun.py (used in MPI
parallel computing) and then starts the SMC sampling.
'''

import os
import numpy as np
from collections import namedtuple

from SMC_mpi import SMC_samples


def run_smc(pdf, par_LB, par_UB, sm_save_path, num_chains, num_steps, num_cpu, python_path, post_script='pre_posterior_i.py', restart_stage_path=None):
    '''
    copy the posterior script into the python path as post_fun.py and then
    start the SMC sampling

    IN:
        pdf: the posterior function to be sampled
        par_LB: lower bound of the parameters
        par_UB: upper bound of the parameters
        sm_save_path: the path for saving the sampling result
        num_chains: how many samples we need to characterize parameters.
                    One sample requires a Markov chain
        num_steps: how many steps for a Markov chain
        num_cpu: how many cpus we want to use. Note num_chains/num_cpu
                 should be integer!
        python_path: where our source code is located in
        post_script: name of the script defining the posterior function,
                     it is copied to python_path/post_fun.py which is used
                     in MPI parallel computing
        restart_stage_path: optional path to a previously saved stage
                     directory (e.g. 'sample1/stage24/'). If given, the
                     sampling is restarted from that stage instead of
                     starting from stage 1. The posterior function and data
                     must be the same as in the original run.
    OUT:
        the sampling result returned by SMC_samples
    '''
    #copy post_script into python path, which is used in MPI parallel computing.
    desired_path_file = python_path + '/post_fun.py'
    #delete the original one
    if os.path.exists(desired_path_file):
        os.remove(desired_path_file)

    #then we copy the posterior script to python path
    cmd = 'cp -f ' + post_script + ' ' + desired_path_file
    print('copy script to desired path:')
    print(cmd)
    os.system(cmd)

    NT1 = namedtuple('NT1', 'N Neff target LB UB numcpu sm_save_path')
    opt = NT1(num_chains, num_steps, pdf, par_LB, par_UB, num_cpu, sm_save_path)
    if not os.path.exists(sm_save_path):
        os.system('mkdir ' + sm_save_path)

    NT2 = namedtuple('NT2', 'allsamples postval beta stage covsmpl resmpl')
    samples = NT2(None, None, None, None, None, None)

    #if we want to restart from a broken stage instead of starting from
    #stage 1, load the saved stage directory given by restart_stage_path
    #(e.g. 'sample1/stage24/') into samples; SMC_samples skips the stage-1
    #prior sampling when samples.allsamples is not None
    if restart_stage_path is not None:
        stage_dir = restart_stage_path
        if not stage_dir.endswith('/'):
            stage_dir += '/'
        allsamples = np.loadtxt(stage_dir+'allsamples', dtype=float, delimiter=',')
        if allsamples.shape[0] != num_chains:
            raise ValueError('restart_stage_path: %d samples found in %s but '
                             'num_chains = %d' % (allsamples.shape[0], stage_dir, num_chains))
        postval = np.loadtxt(stage_dir+'postval', dtype=float, delimiter=',')
        postval = postval.reshape(postval.size, 1)
        beta = np.loadtxt(stage_dir+'beta', dtype=float, delimiter=',')
        beta = beta.reshape(beta.size, 1)
        #the 'stage' file is saved at every stage; if it is missing, derive
        #the stage array from the number of beta values (one per stage)
        if os.path.exists(stage_dir+'stage'):
            stage = np.loadtxt(stage_dir+'stage', dtype=float, delimiter=',').astype(int)
        else:
            stage = np.arange(1, beta.size+1)
        #covsmpl/resmpl are not saved at stage 1 and are recomputed at the
        #next stage anyway; load them only if present
        covsmpl = None
        resmpl  = None
        if os.path.exists(stage_dir+'covsmpl'):
            covsmpl = np.loadtxt(stage_dir+'covsmpl', dtype=float, delimiter=',')
        if os.path.exists(stage_dir+'resmpl'):
            resmpl = np.loadtxt(stage_dir+'resmpl', dtype=float, delimiter=',')
        samples = NT2(allsamples, postval, beta, stage, covsmpl, resmpl)
        print('restart SMC sampling from saved stage: ' + stage_dir)

    # run the SMC sampling
    final = SMC_samples(opt, samples, NT1, NT2)
    return final

import os
t0_cmb=2.725
h = 0.6732117
omega_cdm = 0.12038
Omega_fld = omega_cdm/h**2
omega_b = 0.02238280
tau_reio=0.05430842
A_s = 2.100549e-09
n_s = 0.9660499
YHe = 0.2454006
T_cmb = 2.7225 #
a_ini_over_a_today_default = 3.03e-8
start_large_k_at_tau_h_over_tau_k = 0.078
basedir = os.path.abspath('./')
gdmdir = os.path.join(basedir,'../gdm_files/')
P_k_max_inv_Mpc = 3.

#k_val=kcen*h
common_settings = {# we need to set the output field to something although
                       # the really releveant outpout here will be set with 'k_output_values'
                        #'temperature contributions':'tsw',
                       'gauge':'synchronous',
                        'modes':'s',
                        'lensing':'yes',
                       'output':'tCl,pCl,lCl',
                        'l_max_scalars':3500,
#                         'P_k_max_1/Mpc':P_k_max_inv_Mpc,
                       'N_ur': 1e-10,
                       # value of k we want to polot in [1/Mpc]
                       # LambdaCDM parameters
                       'h':h,
                       'omega_b':omega_b,
                       'omega_cdm':0,
                       'Omega_fld': Omega_fld,
                       'N_gdm': 4,
                        'use_ppf': 'no',
                       'fluid_equation_of_state':'INTP',
                        'a_ini_over_a_today_default':a_ini_over_a_today_default,
                        'start_large_k_at_tau_h_over_tau_k':start_large_k_at_tau_h_over_tau_k,
                       'A_s':A_s,
                       'n_s':n_s,
                       'tau_reio':tau_reio,
                       # Take fixed value for primordial Helium (instead of automatic BBN adjustment)
                       'YHe':YHe,
                        'perturb_sampling_stepsize':0.01,
                        'tol_perturb_integration':1.e-6,
                        'radiation_streaming_approximation':2,
                        'radiation_streaming_trigger_tau_over_tau_k': 240.,
                        'radiation_streaming_trigger_tau_c_over_tau': 100.,
#			'accurate_lensing': 1,
                       }

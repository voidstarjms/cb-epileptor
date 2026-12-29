"""Brian2 simulation of the two-population seizure model (Naze et al. 2015).

Builds two coupled populations (Hindmarsh-Rose excitatory + Morris-Lecar
inhibitory), wires up intra/inter-population chemical synapses with CB1 receptor activation
controlling plasticity, and runs the simulation. Saves output via data_processing.
"""
from brian2 import *
import numpy as np
import data_processing
from typing import Dict, Any

# StateMonitor recording interval used when low_res is True

def run_sim(filepaths: Any, params_dict: Dict[str, Any], cb_on: bool = True,
            save: bool = True, use_timed_array: bool = False,
            low_res: bool = False) -> None:
    """Build both populations and their synapses, run the sim, save the output.

    If cb_on is False, Wpre is dropped from the synaptic current (plasticity
    still evolves but has no effect on the dynamics).

    Args:
        filepaths (Any): FilePaths. Only used when save_to_disk is True; in that
            case save_sim_dict writes to filepaths.data_dir/output.pkl.
        params_dict (Dict[str, Any]): Flat dict from param_loader. Expected keys
            listed in run.REQUIRED_PARAMS.
        cb_on (bool): If False, Wpre is held at 1 in the synaptic current.
        save (bool): If True (default), also pickle the result. Set False
            for in-memory consumption (e.g. sweep jobs that compute metrics
            directly and don't need the full trace on disk).
        use_timed_array (bool): If True, TimedArrays are used for Epop excite,
            coupling strength, Gintra, and Ginter to allow these principal
            variables to be altered over the course of a run. If False, the
            TimedArray values from the parameter file are ignored and the
            respective scalar parameters are used instead.
        low_res (bool): If True, StateMonitors record every DOWNSAMPLE_INTERVAL (params file)
            instead of every defaultclock.dt. Spike monitors are unaffected.

    Returns:
        Dict[str, Any]: sim_data dict as built by data_processing.build_sim_dict.
    """
    # Setup Simulation
    defaultclock.dt = params_dict['TAU_CLOCK'] / params_dict['DT_SCALING']
    print("defaultclock.dt is: ", defaultclock.dt)

    print("============================================In model=============================================")
    print(params_dict)

    # Simulation-control namespace hyper-params (used throughout)
    sim_namespace = {
        'num_cells':    params_dict['NUM_CELLS'],
        'sim_duration': params_dict['SIM_DURATION'],
        'transient':    params_dict['TRANSIENT'],
    }

    # Override timed arrays with scalar values if use_timed_array is False
    if not use_timed_array:
        params_dict['BASE_EXCITE_VALS'] = [params_dict['EPOP_BASE_EXCITE']]
        params_dict['COUPLING_VALS'] = [params_dict['COUPLING_STRENGTH']]

    # Time-varying schedules. Each VALS list is stepped through evenly across SIM_DURATION.
    timed_x_naught = TimedArray(params_dict['BASE_EXCITE_VALS'], dt=params_dict['BASE_EXCITE_DT'])
    timed_coupling_strength = TimedArray(params_dict['COUPLING_VALS'], dt=params_dict['COUPLING_DT'])

    if use_timed_array:
        g_e_to_e_vals = params_dict['G_E_TO_E_VALS']
        g_e_to_i_vals = params_dict['G_E_TO_I_VALS']
        g_i_to_i_vals = params_dict['G_I_TO_I_VALS']
        g_i_to_e_vals = params_dict['G_I_TO_E_VALS']
    else:
        g_e_to_e_vals = [params_dict['G_E_TO_E']]
        g_e_to_i_vals = [params_dict['G_E_TO_I']]
        g_i_to_i_vals = [params_dict['G_I_TO_I']]
        g_i_to_e_vals = [params_dict['G_I_TO_E']]

    # picrotoxin_factor = params_dict.get('PICROTOXIN_FACTOR', 1)
    # if picrotoxin_factor != 1:
    #     g_i_to_i_vals = Quantity(g_i_to_i_vals) * picrotoxin_factor
    #     g_i_to_e_vals = Quantity(g_i_to_e_vals) * picrotoxin_factor

    timed_G_e_to_e = TimedArray(g_e_to_e_vals, dt=params_dict['G_INTRA_DT'])
    timed_G_e_to_i = TimedArray(g_e_to_i_vals, dt=params_dict['G_INTER_DT'])
    timed_G_i_to_i = TimedArray(g_i_to_i_vals, dt=params_dict['G_INTRA_DT'])
    timed_G_i_to_e = TimedArray(g_i_to_e_vals, dt=params_dict['G_INTER_DT'])
    
    # --- Population 1: Hindmarsh-Rose ---
    pop1_namespace = {
        'a': params_dict['EPOP_A'], 'b': params_dict['EPOP_B'], 'c': params_dict['EPOP_C'],
        'd': params_dict['EPOP_D'], 's': params_dict['EPOP_S'], 'I_app_1': params_dict['EPOP_I_APP'],
        'x_naught': params_dict['EPOP_BASE_EXCITE'], 'r': params_dict['EPOP_R'],
        'sigma_1': params_dict['EPOP_SIGMA'], 'tau': params_dict['TAU_CLOCK'],
        'ISOLATE': params_dict['ISOLATE'], 'NOISE_INIT_OFFSET': params_dict['NOISE_INIT_OFFSET'],
        'Wmax': params_dict['W_MAX'],
        'I_scale': params_dict['I_SCALE'],
        'J': params_dict['COUPLING_STRENGTH'],
        'timed_G_e_to_e': timed_G_e_to_e,
        'timed_G_e_to_i': timed_G_e_to_i,
        'timed_G_i_to_i': timed_G_i_to_i,
        'timed_G_i_to_e': timed_G_i_to_e,
    }

    pop1_eqs = '''
    dx/dt = (y - a * x ** 3 + b * x ** 2 - z + I_app_1
        + ISOLATE * (timed_coupling_strength(t) * (x_bar - x)
        + Wmax * xi * sqrt(second)
        + sigma_1 * (I_syn_intra + I_syn_inter) / I_scale)) / tau : 1
    dy/dt = (c - d * x ** 2 - y) / tau : 1
    dz/dt = r * (s * (x + ISOLATE * x2_bar - timed_x_naught(t)) - z_bar) : 1

    x_bar : 1
    z_bar : 1
    x2_bar : 1
    I_syn_intra : amp
    I_syn_inter : amp
    x0_t = timed_x_naught(t) : 1
    ce_t = timed_coupling_strength(t) : 1
    g_e_to_e_t = timed_G_e_to_e(t) : siemens
    g_e_to_i_t = timed_G_e_to_i(t) : siemens
    g_i_to_i_t = timed_G_i_to_i(t) : siemens
    g_i_to_e_t = timed_G_i_to_e(t) : siemens
    '''

    N1 = NeuronGroup(sim_namespace['num_cells'], pop1_eqs, method='euler',
                     threshold=params_dict['EPOP_THRESHOLD'], reset='',
                     namespace=pop1_namespace, refractory=params_dict['EPOP_REFRACTORY_CONDITION'])

    N1.x = np.ones(sim_namespace['num_cells']) * (timed_x_naught(0 * second)+ pop1_namespace['NOISE_INIT_OFFSET']) + randn(sim_namespace['num_cells']) * pop1_namespace['Wmax']
    N1.y = 'c - d*x**2'
    N1.z = '(s*(x - timed_x_naught(0 * second)))'

    # Population 1 Averaging
    exc_averaging_eqs ='''
    x_bar_post = x_pre / num_cells : 1 (summed)
    z_bar_post = z_pre / num_cells : 1 (summed)
    '''
    gap_junctions_1 = Synapses(N1, N1, exc_averaging_eqs, namespace={'num_cells': sim_namespace['num_cells']})
    gap_junctions_1.connect()


    # --- Population 2: Morris-Lecar ---
    pop2_namespace = {
        'Cm': params_dict['IPOP_CM'], 'I_app_2': params_dict['IPOP_I_APP'], 'gL': params_dict['IPOP_GL'],
        'E_L': params_dict['IPOP_E_L'], 'gK': params_dict['IPOP_GK'], 'E_K': params_dict['IPOP_E_K'],
        'gCa': params_dict['IPOP_GCA'], 'E_Ca': params_dict['IPOP_E_CA'],
        'h_Ca': params_dict['IPOP_H_CA'], 'lambda_Ca': params_dict['IPOP_LAMBDA_CA'], 'h_K': params_dict['IPOP_H_K'], 'lambda_K': params_dict['IPOP_LAMBDA_K'],
        'phi': params_dict['IPOP_PHI'], 'sigma_2': params_dict['IPOP_SIGMA'],
        'Wmax': params_dict['W_MAX'],
        'ISOLATE': params_dict['ISOLATE'],
        'J': params_dict['COUPLING_STRENGTH'], 
        'ml_z_bar_scale': params_dict['IPOP_Z_BAR_SCALE'],
        'ml_z_bar_offset': params_dict['IPOP_Z_BAR_OFFSET'],
    }

    pop2_eqs = '''
    dv/dt = (I_app_2 - gL*(v-E_L) - gK*n*(v-E_K) - gCa*m_inf*(v-E_Ca)
        + ISOLATE * (sigma_2 * (Wmax * xi * sqrt(second)
        + timed_coupling_strength(t) * (x_bar - x) - ml_z_bar_scale * (z_bar - ml_z_bar_offset))
        + (I_syn_intra + I_syn_inter))) / Cm : volt
    dn/dt = phi * (n_inf - n) / tau_n : 1

    m_inf = 0.5 * (1 + tanh((v - h_Ca) / lambda_Ca)) : 1
    n_inf = 0.5 * (1 + tanh((v - h_K) / lambda_K)) : 1
    tau_n = 1 / cosh((v - h_K) / (2 * lambda_K)) : 1

    x = v/(20 * mV) : 1

    x_bar : 1
    z_bar : 1
    I_syn_inter : amp
    I_syn_intra : amp
    '''

    N2 = NeuronGroup(sim_namespace['num_cells'], pop2_eqs, method='euler',
                     threshold=params_dict['IPOP_THRESHOLD'], reset='',
                     namespace=pop2_namespace, refractory=params_dict['IPOP_REFRACTORY_CONDITION'])

    N2.v = pop2_namespace['E_L'] * np.ones(sim_namespace['num_cells']) + \
           randn(sim_namespace['num_cells']) * pop2_namespace['Wmax'] * volt
    N2.n = 'n_inf'

    # Population 2 Averaging
    inh_averaging_eqs ='''
    x_bar_post = x_pre / num_cells : 1 (summed)
    '''
    gap_junctions_2 = Synapses(N2, N2, inh_averaging_eqs, namespace={'num_cells': sim_namespace['num_cells']})
    gap_junctions_2.connect()


    # --- Synapses ---
    syn_namespace = {
        'pct_connect': params_dict['PCT_CONNECT'],
        'Tmax': params_dict['SYN_TMAX'],
        'Vt': params_dict['SYN_VT'],
        'Kp': params_dict['SYN_KP'],
        'tau_wpre': params_dict['TAU_WPRE'],
        'tau_cb1_act': params_dict['TAU_CB1_ACT'],
        'theta_ltd_start': params_dict['THETA_LTD_START'],
        'theta_ltd_end': params_dict['THETA_LTD_END'],
        'theta_ltp_start': params_dict['THETA_LTP_START'],
        'A_ltp': params_dict['A_LTP'],
        'A_ltd': params_dict['A_LTD'],
        'timed_G_e_to_e': timed_G_e_to_e,
        'timed_G_e_to_i': timed_G_e_to_i,
        'timed_G_i_to_i': timed_G_i_to_i,
        'timed_G_i_to_e': timed_G_i_to_e,
        'cb1_act_sigmoid_shift': params_dict['CB1_ACT_SIGMOID_SHIFT'],
        'cb1_act_sigmoid_slope': params_dict['CB1_ACT_SIGMOID_SLOPE'],
        'E_exc': params_dict['SYN_E_EXC'],
        'alpha_exc': params_dict['SYN_ALPHA_EXC'],
        'beta_exc': params_dict['SYN_BETA_EXC'],
        'E_inh': params_dict['SYN_E_INH'],
        'alpha_inh': params_dict['SYN_ALPHA_INH'],
        'beta_inh': params_dict['SYN_BETA_INH'],
        'exc_cb1_act_rise': params_dict['CB1_ACT_RISE_EXC_CBD'] if params_dict['CBD_ON'] else params_dict['CB1_ACT_RISE_EXC_NO_CBD'],
        'inh_cb1_act_rise': params_dict['CB1_ACT_RISE_INH_CBD'] if params_dict['CBD_ON'] else params_dict['CB1_ACT_RISE_INH_NO_CBD'],
        'cb1_act_decay': params_dict['CB1_ACT_DECAY_CBD'] if params_dict['CBD_ON'] else params_dict['CB1_ACT_DECAY_NO_CBD'],
    }

    syn_input_scale = 1/pop1_namespace['sigma_1']

    syn_eqs_pre = '''
        du/dt = (alpha * T * (1 - u) - beta * u) : 1 (clock-driven)
        T = Tmax / (1 + exp(-(x_pre * syn_input_scale * mvolt - Vt) / Kp)) : mM

        plasticity = 1 - A_ltd * int(cb1_act > theta_ltd_start) * int(cb1_act < theta_ltd_end) + A_ltp * int(cb1_act > theta_ltp_start) : 1
        dWpre/dt = (plasticity - Wpre) / tau_wpre : 1 (clock-driven)
        sigma_cb1_act = 1 / (1 + exp(-(x_post + cb1_act_sigmoid_shift) / cb1_act_sigmoid_slope)) : 1

        E : volt
        alpha : mmolar ** -1 * second ** -1
        beta : second ** -1
    '''

    exc_cb1_act_eq = '''
        dcb1_act/dt = (exc_cb1_act_rise * sigma_cb1_act - cb1_act_decay * cb1_act) / tau_cb1_act : 1 (clock-driven)
    '''
    inh_cb1_act_eq = '''
        dcb1_act/dt = (inh_cb1_act_rise * sigma_cb1_act - cb1_act_decay * cb1_act) / tau_cb1_act : 1 (clock-driven)
    '''

    wpre_term = 'Wpre' if cb_on else '1'

    # Excitatory synapses
    # S1_to_1: pre=Pop1, post=Pop1
    e_to_e_syn_eqs = f'''
    I_syn_intra_post = (-timed_G_e_to_e(t) * u * (x_post * syn_input_scale * mvolt - E)) * {wpre_term} : amp (summed)
    ''' + syn_eqs_pre + exc_cb1_act_eq

    # S1_to_2: pre=Pop1, post=Pop2
    e_to_i_syn_eqs = f'''
    I_syn_inter_post = (-timed_G_e_to_i(t) * u * (x_post * syn_input_scale * mvolt - E)) * {wpre_term} : amp (summed)
    ''' + syn_eqs_pre + exc_cb1_act_eq

    # Inhibitory synapses
    # S2_to_2: pre=Pop2, post=Pop2
    i_to_i_syn_eqs = f'''
    I_syn_intra_post = (-timed_G_i_to_i(t) * u * (x_post * syn_input_scale * mvolt - E)) * {wpre_term} : amp (summed)
    ''' + syn_eqs_pre + inh_cb1_act_eq

    # S2_to_1: pre=Pop2, post=Pop1
    i_to_e_syn_eqs = f'''
    I_syn_inter_post = (-timed_G_i_to_e(t) * u * (x_post * syn_input_scale * mvolt - E)) * {wpre_term} : amp (summed)
    ''' + syn_eqs_pre + inh_cb1_act_eq

    # Exc-to-Exc synapses
    S1_to_1 = Synapses(N1, N1, e_to_e_syn_eqs, method='euler', namespace=syn_namespace)
    S1_to_1.connect(p=syn_namespace['pct_connect'])
    S1_to_1.E = syn_namespace['E_exc']
    S1_to_1.alpha = syn_namespace['alpha_exc']
    S1_to_1.beta = syn_namespace['beta_exc']
    S1_to_1.Wpre = 1
    S1_to_1.cb1_act = (np.ones(S1_to_1.N[:]) + randn(S1_to_1.N[:])) * params_dict['THETA_LTD_START'] / 2

    # Exc-to-Inh synapses
    S1_to_2 = Synapses(N1, N2, e_to_i_syn_eqs, method='euler', namespace=syn_namespace)
    S1_to_2.connect(p=syn_namespace['pct_connect'])
    # Pass HR's z_bar into ML so pop2's eqs can read it.
    S1_to_2.run_regularly('z_bar_post = z_bar_pre', dt=defaultclock.dt)
    S1_to_2.E = syn_namespace['E_exc']
    S1_to_2.alpha = syn_namespace['alpha_exc']
    S1_to_2.beta = syn_namespace['beta_exc']
    S1_to_2.Wpre = 1
    S1_to_2.cb1_act = (np.ones(S1_to_2.N[:]) + randn(S1_to_2.N[:])) * params_dict['THETA_LTD_START'] / 2

    # Inh-to-Inh synapses
    S2_to_2 = Synapses(N2, N2, i_to_i_syn_eqs, method='euler', namespace=syn_namespace)
    S2_to_2.connect(p=syn_namespace['pct_connect'])
    S2_to_2.E = syn_namespace['E_inh']
    S2_to_2.alpha = syn_namespace['alpha_inh']
    S2_to_2.beta = syn_namespace['beta_inh']
    S2_to_2.Wpre = 1
    S2_to_2.cb1_act = (np.ones(S2_to_2.N[:]) + randn(S2_to_2.N[:])) * params_dict['THETA_LTD_START'] / 2

    # Inh-to-Exc
    S2_to_1 = Synapses(N2, N1, i_to_e_syn_eqs, method='euler', namespace=syn_namespace)
    S2_to_1.connect(p=syn_namespace['pct_connect'])
    # Pass ML's x_bar into HR as x2_bar so pop1's dz/dt can read it.
    S2_to_1.run_regularly('x2_bar_post = x_bar_pre', dt=defaultclock.dt)
    S2_to_1.E = syn_namespace['E_inh']
    S2_to_1.alpha = syn_namespace['alpha_inh']
    S2_to_1.beta = syn_namespace['beta_inh']
    S2_to_1.Wpre = 1
    S2_to_1.cb1_act = (np.ones(S2_to_1.N[:]) + randn(S2_to_1.N[:])) * params_dict['THETA_LTD_START'] / 2

    # Run the transient before attaching monitors so it isn't recorded.
    run(sim_namespace['transient']*second)

    monitor_dt = params_dict['DOWNSAMPLE_INTERVAL'] if low_res else defaultclock.dt

    # Population state monitors
    M_N1 = StateMonitor(N1, ['x', 'y', 'z', 'I_syn_inter', 'I_syn_intra'], record=True, dt=monitor_dt)
    M_N2 = StateMonitor(N2, ['x', 'n', 'I_syn_intra', 'I_syn_inter'], record=True, dt=monitor_dt)
    # Parameter state monitor
    M_PARAM = StateMonitor(
        N1, ['x0_t', 'ce_t', 'g_e_to_e_t', 'g_e_to_i_t', 'g_i_to_i_t', 'g_i_to_e_t'],
        record=0, dt=monitor_dt,
    )
    # Population spike monitors
    SM_N1 = SpikeMonitor(N1)
    SM_N2 = SpikeMonitor(N2)
    # Synaptic plasticity state monitors
    M_S1_1 = StateMonitor(S1_to_1, ['Wpre', 'cb1_act', 'u'], record=True, dt=monitor_dt)
    M_S1_2 = StateMonitor(S1_to_2, ['Wpre', 'cb1_act', 'u'], record=True, dt=monitor_dt)
    M_S2_2 = StateMonitor(S2_to_2, ['Wpre', 'cb1_act', 'u'], record=True, dt=monitor_dt)
    M_S2_1 = StateMonitor(S2_to_1, ['Wpre', 'cb1_act', 'u'], record=True, dt=monitor_dt)
    
    # Run
    run(sim_namespace['sim_duration'])
    sim_data = data_processing.pack_data(params_dict, M_N1, M_N2, SM_N1, SM_N2, M_S1_1, M_S1_2, M_S2_1, M_S2_2, cb_on=cb_on, M_param=M_PARAM)
    if save == True:
        data_processing.save_data(filepaths, sim_data)
    return sim_data

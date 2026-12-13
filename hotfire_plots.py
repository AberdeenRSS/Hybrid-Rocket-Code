import h5py
import os
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
import numpy as np
import scipy
import scipy.integrate

OUT_DIR = 'data/r2s_26/hotfire_plots/'
TIME_START = 6
TIME_END = 9.5
NITROUS_CUTOFF = 60

#Open the H5 file in read mode
with h5py.File('data/r2s_26/Aberdeen_3-Hotfire.h5', 'r') as file:

    keys = list(file['channels'].keys())

    start_index     = [i for i, x in enumerate(file['channels'][keys[0]]['time']) if x > TIME_START][0]
    end_index       = [i for i, x in enumerate(file['channels'][keys[0]]['time']) if x > TIME_END][0]


    thrust_channel = file['channels']['THRUST_STAND_LC1_CALIBRATED']

    time    = np.array(thrust_channel['time'])
    dt = time[1] - time[0]

    thrust_values  = np.array(thrust_channel['data'])
    # Zero thrust values relative to start of fire
    thrust_values -= thrust_values[start_index] 

    nitrous_mass_flow_channel = file['channels']['NOS_FT1']
    nitrous_mass_flow_values  = np.array(nitrous_mass_flow_channel['data'])


    chamber_press_channel = file['channels']['R2S_PT_1']
    chamber_press_values = np.array(chamber_press_channel['data'])


    # Zero nitrous flow values relative to their min value (this is an assumption as it gets us realistic isp values)
    # nitrous_mass_flow_values -= np.min(nitrous_mass_flow_values[start_index:end_index])

    os.makedirs(OUT_DIR, exist_ok=True)


    plt.figure(figsize=(8, 8))
    plt.title('Hotfire 1 (30 bar, 2s)')
    fig, axes = plt.subplots(2, 2)
    fig.tight_layout() 

    plt.subplot(221)

    plt.title('Thrust')
    # plt.grid()
    plt.plot(time[start_index:end_index], thrust_values[start_index:end_index]/1000, 'o', color='0', ms=0.5)
    # plt.axvline(NITROUS_CUTOFF, label=f'Nitrous cutoff ({NITROUS_CUTOFF:.2f}s)', ls='--', color='r')

    # plt.xlabel('Time (s)')
    plt.ylabel('Thrust (kN)')

    plt.subplot(222)
    plt.title('Chamber pressure')
    # plt.grid()

    plt.plot(time[start_index:end_index], chamber_press_values[start_index:end_index], 'o', color='0', ms=0.5)

    # plt.xlabel('Time (s)')
    plt.ylabel('Pressure (bar)')

    plt.subplot(223)
    plt.title('Nitrous flow rate')
    # plt.grid()

    plt.plot(time[start_index:end_index], nitrous_mass_flow_values[start_index:end_index], 'o', color='0', ms=0.5)

    plt.xlabel('Time (s)')
    plt.ylabel('Flow rate ($kg s^{-1}$)')
    

    plt.subplot(224)
    plt.title('Specific impulse')
    plt.plot(time[start_index:end_index], (thrust_values[start_index:end_index]/(nitrous_mass_flow_values[start_index:end_index] + 0.5/3.25))/9.81, 'o', color='0', ms=0.5)
    # plt.grid(which='both')

    # plt.yticks([0, 50, 100, 150, 200, 250, 300])

    plt.xlabel('Time (s)')
    plt.ylabel('Isp (s)')


    plt.savefig(f'{OUT_DIR}/hotfire_1.png', dpi=300, bbox_inches='tight')
    plt.close()

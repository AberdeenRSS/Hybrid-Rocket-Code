import math
import os
from common.basic_rocket_sim import RocketSim
from common.cira_atmosphere_model import CiraAtmosphereModel
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

T_FIRE_MAX_ = 60
T_MAX = 200
DT = 0.001
OUT = './mach-26-drag'

os.makedirs(f'./{OUT}', exist_ok=True)

mach_26_drag = pd.read_csv('./mach-26-drag/drag.csv')
mach_number = mach_26_drag['speed']/340.29
drag = mach_26_drag['total_force']


cira_model = CiraAtmosphereModel()
cira_model.import_data('./data/atmosphere/cira_nhant.txt', 14)

LAT = 67 # (Aberdeen)

# Air density interpolated using cira at Aberdeen latitude
air_density_model = lambda h: cira_model.get_density_interpolated(h, LAT) 
air_temp_model = lambda h: cira_model.get_temp_interpolated(h, LAT)

drag_model = lambda M: np.interp(M, mach_number, drag)

    
rocket = RocketSim(5.85-1.177, 1.177, 207, 660, None, None, air_temp_model, drag_model, air_density_model)
result = rocket.simulate_to_impact(0.01)

print(f'Max alt: {np.max(result[:, 1]):.2f}')

plt.figure(figsize=(4, 2))

plt.plot(result[:, 0], result[:, 1])
plt.xlabel('Time ($s$)')
plt.ylabel('Altitude ($m$)')
plt.savefig(f'./{OUT}/time_vs_alt.png', bbox_inches='tight', dpi=300)
plt.close()

plt.figure(figsize=(4, 2))

plt.plot(result[:, 0], result[:, 2])
plt.xlabel('Time ($s$)')
plt.ylabel('Velocity ($m s^{-1}$)')
plt.savefig(f'./{OUT}/time_vs_speed.png', bbox_inches='tight', dpi=300)



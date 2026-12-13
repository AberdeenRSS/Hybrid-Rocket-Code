import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common.cira_atmosphere_model import CiraAtmosphereModel


egg_timer_data = pd.read_csv('./mach-26-data/dtl4.csv')

fluctus_data = pd.read_csv('./mach-26-data/flightData.csv', delimiter=';')

fluctus_time = fluctus_data['time (ms)']/1000
fluctus_time = fluctus_time - fluctus_time[0]
fluctus_time = fluctus_time - 1

plt.figure(figsize=(6, 4))
plt.plot(egg_timer_data['T'], egg_timer_data['Alt']*0.3048, label='Egg Timer Quantum')
plt.plot(fluctus_time, fluctus_data['baro-altitude (m)'], label='Fluctus')
# plt.plot(fluctus_time, fluctus_data['dedrck-v-speed (m/s)'], label='Fluctus Speed')


plt.legend()

plt.xlabel('Time (s)')
plt.ylabel('Alt (m)')


plt.savefig('./mach-26-data/alt.png')
plt.close()

plt.figure(figsize=(6, 4))
plt.plot(egg_timer_data['T'], egg_timer_data['Veloc']*0.3048, label='Egg Timer Quantum')
plt.plot(fluctus_time, fluctus_data['dedrck-v-speed (m/s)'], label='Fluctus')

plt.legend()

plt.savefig('./mach-26-data/velocity.png')
plt.close()

cira_model = CiraAtmosphereModel()
cira_model.import_data('./data/atmosphere/cira_nhant.txt', 14)

pressure_at_alt = np.array([cira_model.get_pressure_interpolated(h) for h in fluctus_data['baro-altitude (m)']])
# temp_at_alt = np.array([cira_model.get_temp_interpolated(h, 55.26) for h in fluctus_data['baro-altitude (m)']])
density_at_alt = np.array([cira_model.get_density_interpolated(h, 55.26) for h in fluctus_data['baro-altitude (m)']])



mach = fluctus_data['dedrck-v-speed (m/s)'] / np.sqrt(1.4*pressure_at_alt/density_at_alt)

plt.figure(figsize=(6, 4))
plt.plot(fluctus_time, mach)

plt.legend()

plt.xlabel('Time (s)')
plt.ylabel('Mach number')

plt.xlim(-2, 25)

plt.yticks([0, 0.2, 0.4, 0.6, 0.8, 1])

plt.savefig('./mach-26-data/mach.png')
plt.close()


print(f'Mach: {np.max(mach):.3f} ')
# plt.figure(figsize=(6, 4))
# plt.plot(egg_timer_data['T'], egg_timer_data['FVeloc']*0.3048, label='Egg Timer Quantum')
# plt.plot(fluctus_time, fluctus_data['dedrck-v-speed (m/s)'], label='Fluctus')

# plt.legend()

# plt.savefig('./mach-26-data/speed.png')
# plt.close()


print(f'Fluctus max alt: {np.max(fluctus_data["baro-altitude (m)"]):.1f}m')
print(f'Egg max alt: {np.max(egg_timer_data["Alt"])*0.3048:.1f}m')

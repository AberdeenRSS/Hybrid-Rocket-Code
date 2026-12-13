import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv('./mach-25-drag/drag.csv')


plt.figure(figsize=(5, 3))

plt.plot(df['speed'], df['total_force'], label='Total')
plt.plot(df['speed'], df['force_launch_vehicle'], label='Launch vehicle')
plt.plot(df['speed'], df['force_payload'], label='Payload')

plt.xlabel('Speed ($ms^{-1}$)')
plt.ylabel('Drag ($N$)')
plt.legend()

plt.savefig('./drag.png', bbox_inches='tight', dpi=300)
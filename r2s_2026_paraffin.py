import math
import nitrous_engine_sim
from nitrous_engine_sim import assign_engine_parameters, load_default_prop, Cengines
from nitrous_engine_sim.engine_file_reader import read_engine_file
from nitrous_engine_sim.result_helper import get_running_results
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

MAX_ITERATIONS = 200000
DT = 0.001
T_MAX = 2

engine_parameters = read_engine_file('data/aberdeen_r2s.engine')

def set_engine_geometry(engine):
    # engine.ox_initial_tank_pressure_bar = 80
    # engine.ox_initial_tank_pressure_bar = 62.5
    engine.ox_initial_tank_pressure_bar = 30

    engine.ox_tank_volume = 30/1000
    engine.ox_initial_temp_C = 20

    # engine.ox_orifice_number = 30
    # engine.ox_orifice_diameter = 0.0007*2

    engine.ox_orifice_number = 8
    engine.ox_orifice_diameter = 0.002

    engine.ox_feed_model = 1

    engine.fuel_orifice_number = 0

    engine.charge_length = 0.3
    engine.charge_radius = 0.0625
    # engine.charge_radius = 0.0993/2

    engine.centre_port_radius = 0.02
    # engine.centre_port_radius = 0.055

    engine.port_max_radius = engine.charge_radius

    engine.pre_comb_chamber_length = 0.15
    engine.post_comb_chamber_length = 0.195

    engine.nozzle_efficiency = 1
    engine.nozzle_throat_rdot = 0
    engine.nozzle_area_ratio = 6
    engine.nozzle_throat_diameter = 0.011*2

# Prepare sim
def prepare_sim(engine,dt):
    engine.delta_time = dt

    engine.burn_status = 0
    engine.initialize_engine()

    engine.burn_status = 1
    engine.ignition = True

    engine.surpress_mixture_out_of_range = True

def simulate(engine, MAX_ITERATIONS):
    i = 0
    last_fault = 0
    total_impulse = 0
    total_thrust = 0

    res = list()
    engine.simulate_engine()

    initial_radius = engine.centre_port_radius


    while engine.burn_status == 1 and i < MAX_ITERATIONS and engine.burn_time < T_MAX:
        engine.simulate_engine()

        total_impulse += engine.thrust*engine.delta_time

        # engine.nozzle_throat_diameter = 0.011*2 + (engine.burn_time*0.003)


        if engine._fault != last_fault:
            if engine._fault > 0:
                print(f'New engine fault at {engine.burn_time:.3f}s: {nitrous_engine_sim.get_error_msg(engine._fault)}')
            else:
                print(f'All faults cleared at {engine.burn_time:.3f}s')
            last_fault = engine._fault

        total_thrust += engine.thrust
        r = get_running_results(engine)
        r['chamber_temperature_K'] = engine.chamber_temperature_K
        r['fuel_mdot'] = engine.fuel_mdot
        res.append(r)
        i += 1

    avg_thrust = total_thrust/i
    
    df = pd.DataFrame(res)
    initial_radius = df['centre_port_radius'][0]
    final_radius = df['centre_port_radius'][len(df['centre_port_radius'])-1]
    fuel_volume_spent = (final_radius**2 - initial_radius**2)*math.pi*engine.charge_length
    fuel_mass_spent = fuel_volume_spent*engine.solid_propellant_density

    c_star = df['chamber_pressure_bar']*100000*((engine.nozzle_throat_diameter/2)**2)*math.pi/(df['ox_mdot'] + df['fuel_mdot'])

    print(f'    Iterations: {i}')
    print(f'    Result data points: {len(res)}')
    print(f'    Engine burn time: {engine.burn_time:.2f} s')
    print(f'    Total impulse: {total_impulse:.2f} Ns')
    print(f'    Engine specific impulse: {engine.average_ISP:.2f} s')
    print(f'    Oxidizer spent: {(engine.ox_initial_liquid_mass - engine.ox_tank_liquid_mass):.2f} kg')
    print(f'    Fuel spent: {fuel_mass_spent:.2f} kg')
    print(f'    Port size: {( engine.centre_port_radius)*1000:.2f} mm')
    print(f'    Ox mdot: {np.median(df["ox_mdot"]):.2f}kg/s')
    print(f'    Thrust: {np.median(df["thrust"]/1000):.2f}kN')
    print(f'    C*: {np.median(c_star):.2f}')
    print(f'    {np.median(df["chamber_pressure_bar"]):.2f} bar')



    return df, total_impulse, total_thrust

def add_ox_flux(df: pd.DataFrame):
    df['ox_flux'] = df['total_inflow']/(math.pi*df['centre_port_radius']**2) # kg/(s*m^2)


# Lin-lin liu et. al. own fit
# engine.regression_a = 0.00005480
# engine.regression_n = 0.47692
# engine.regression_m = 0

# # F3 sample: 90% Paraffin + 10% PE wax
# engine.regression_a = 0.0003526
# engine.regression_n = 0.537
# engine.regression_m = 0

# F5 sample: 80% Paraffin + 20% PE wax
# engine.regression_a = 0.000299
# engine.regression_n = 0.551
# engine.regression_m = 0

# B70 beeswax
# engine.regression_a = 0.000096
# engine.regression_n = 0.54
# engine.regression_m = 0

# Magic Paraffin + PE wax combination
# engine.regression_a = 0.00015
# engine.regression_n = 0.65
# engine.regression_m = 0

# Pure Paraffin 
# Shani Sisi et. al. 
engine = Cengines()
engine.load_prop('./data/L_Nitrous_S_Paraffin.propep', 'L_Nitrous_S_CUSTOM')
assign_engine_parameters(engine, engine_parameters)
set_engine_geometry(engine)
engine.solid_propellant_density = 900
engine.regression_a = 0.000104 
engine.regression_n = 0.67
engine.regression_m = 0
prepare_sim(engine, DT)
print('Simulating paraffin...')
weinstein_res, weinstein_total_impulse, weinstein_thrust = simulate(engine, MAX_ITERATIONS)
print(f'Paraffin I: {weinstein_total_impulse:.2f}Ns')
add_ox_flux(weinstein_res)

# Stanford/NASA Ames (claimed)
engine2 = Cengines()
engine2.load_prop('./data/L_Nitrous_S_Paraffin.propep', 'L_Nitrous_S_CUSTOM')
assign_engine_parameters(engine2, engine_parameters)
set_engine_geometry(engine2)
engine2.solid_propellant_density = 900
engine2.regression_a = 0.000155
engine2.regression_n = 0.5
engine2.regression_m = 0
# engine2.charge_length = 0.4
# engine2.pre_comb_chamber_length = 0.13
prepare_sim(engine2, DT)
print('Simulating stanford claimed...')
stanford_res, stanford_total_impulse, stanford_thrust = simulate(engine2, MAX_ITERATIONS)
print(f'Paraffin I: {stanford_total_impulse:.2f}Ns')
add_ox_flux(stanford_res)

# stanford_c/NASA Ames (fitted)
engine3 = Cengines()
engine3.load_prop('./data/L_Nitrous_S_Paraffin.propep', 'L_Nitrous_S_CUSTOM')
assign_engine_parameters(engine3, engine_parameters)
set_engine_geometry(engine3)
engine3.solid_propellant_density = 900
engine3.regression_a = 0.00021
engine3.regression_n = 0.5
engine3.regression_m = 0
# engine3.charge_length = 0.3
# engine3.pre_comb_chamber_length = 0.13
prepare_sim(engine3, DT)
print('Simulating stanford_c calculated...')
stanford_c_res, stanford_c_total_impulse, stanford_c_thrust = simulate(engine3, MAX_ITERATIONS)
print(f'Paraffin I: {stanford_c_total_impulse:.2f}Ns')
add_ox_flux(stanford_c_res)

#A.C. Karp regression rate
# engine4 = Cengines()
# engine4.load_prop('./data/L_Nitrous_S_Paraffin.propep', 'L_Nitrous_S_CUSTOM')
# assign_engine_parameters(engine3, engine_parameters)
# set_engine_geometry(engine3)
# engine4.solid_propellant_density = 900
# engine4.regression_a = 0.0000781
# engine4.regression_n = 0.545
# engine4.regression_m = 0
# # engine3.charge_length = 0.3
# # engine3.pre_comb_chamber_length = 0.13
# prepare_sim(engine4, DT)
# print('Simulating stanford_c calculated...')
# karp_c_res, karp_c_total_impulse, karp_c_thrust = simulate(engine4, MAX_ITERATIONS)
# print(f'Paraffin I: {karp_c_total_impulse:.2f}Ns')
# add_ox_flux(karp_c_res)


def plot_series(df: pd.DataFrame, series_name: str, label: str, multiplier: float = 1, invert: bool = False):
    values = 1/(df[series_name]*multiplier) if invert else df[series_name]*multiplier
    plt.plot(df['time'], values, label=label)

series = [
    (weinstein_res, 'Shani Sisi et. al. '),
    (stanford_res, 'Anthony McCormick \n et. al.'),
    (stanford_c_res, 'Eric Dorian et. al.'),
    # (karp_c_res, 'A.C. Karp')
]

plt.figure(figsize=(10,8))
plt.subplot(3, 3, 1)
plt.subplots_adjust(wspace=0.32)

print(series[1][0].columns)

plt.annotate('Ox mass flow rates',
            xy=(0.3, 0.9), xycoords='axes fraction',
            textcoords='offset points',
            size=11,
            bbox=dict(boxstyle="round", fc=(0.7, 0.7, 0.7), ec="none")
        )
for s, l in series:
    plot_series(s, 'ox_mdot', l)
# plt.legend()
# plt.xlabel('Time (s)')
plt.ylabel('$kg \\ s^{-1}$')

plt.subplot(3, 3, 2)

# plt.title('Thrust')
plt.annotate('Thrust',
            xy=(0.15, 0.1), xycoords='axes fraction',
            textcoords='offset points',
            size=11,
            bbox=dict(boxstyle="round", fc=(0.7, 0.7, 0.7), ec="none")
        )
for s, l in series:
    plot_series(s, 'thrust', l, 1/1000)
# plt.xlabel('Time (s)')
plt.ylabel('$kN$')

plt.subplot(3, 3, 3)

# plt.title()
plt.annotate('Chamber pressure',
            xy=(0.15, 0.1), xycoords='axes fraction',
            textcoords='offset points',
            size=11,
            bbox=dict(boxstyle="round", fc=(0.7, 0.7, 0.7), ec="none")
        )
for s, l in series:
    plot_series(s, 'chamber_pressure_bar', l)
# plt.xlabel('Time (s)')
plt.legend()
plt.ylabel('$bar$')

plt.subplot(3, 3, 4)

# plt.title('Nozzle exit pressure')
plt.annotate('Nozzle exit pressure',
            xy=(0.15, 0.1), xycoords='axes fraction',
            textcoords='offset points',
            size=11,
            bbox=dict(boxstyle="round", fc=(0.7, 0.7, 0.7), ec="none")
        )
for s, l in series:
    plot_series(s, 'nozzle_exit_pressure', l, 1/1e5)
# plt.xlabel('Time (s)')
plt.ylabel('$bar$')

plt.subplot(3, 3, 5)

# plt.title('Fuel grain hole size')
plt.annotate('Fuel grain hole size',
            xy=(0.2, 0.1), xycoords='axes fraction',
            textcoords='offset points',
            size=11,
            bbox=dict(boxstyle="round", fc=(0.7, 0.7, 0.7), ec="none")
        )
for s, l in series:
    plot_series(s, 'centre_port_radius', l, 1000)
# plt.xlabel('Time (s)')
plt.ylabel('$mm$')

plt.subplot(3, 3, 6)

# plt.title('Oxygen remaining mass')
plt.annotate('Oxidizer \nremaining mass',
            xy=(0.1, 0.1), xycoords='axes fraction',
            textcoords='offset points',
            size=11,
            bbox=dict(boxstyle="round", fc=(0.7, 0.7, 0.7), ec="none")
        )
for s, l in series:
    plot_series(s, 'ox_tank_contents_mass', l)
# plt.xlabel('Time (s)')
plt.ylabel('$kg$')

plt.subplot(3, 3, 7)

# plt.title('Oxidizer to fuel ratio')
plt.annotate('Oxidizer to fuel ratio',
            xy=(0.1, 0.8), xycoords='axes fraction',
            textcoords='offset points',
            size=11,
            bbox=dict(boxstyle="round", fc=(0.7, 0.7, 0.7), ec="none")
        )
for s, l in series:
    plot_series(s, 'fuel_to_ox_ratio', l, invert=True)
plt.xlabel('Time (s)')
plt.ylabel('O/F')

plt.subplot(3, 3, 8)

# plt.title('Specific impulse')
plt.annotate('Specific impulse',
            xy=(0.1, 0.1), xycoords='axes fraction',
            textcoords='offset points',
            size=11,
            bbox=dict(boxstyle="round", fc=(0.7, 0.7, 0.7), ec="none")
        )
for s, l in series:
    plot_series(s, 'specific_impulse', l)
plt.xlabel('Time (s)')
plt.ylabel('$s$')

plt.subplot(3, 3, 9)

# plt.title('Oxygen flux')
# for s, l in series:
#     plot_series(s, 'ox_flux', l)
# plt.xlabel('Time (s)')
# plt.ylabel('Flux (kg/(s m^2))')

# plt.savefig('./output/r2s_2026/paraffin.png', bbox_inches='tight')

# plt.title('Chamber temp')
plt.annotate('Chamber temp',
            xy=(0.3, 0.1), xycoords='axes fraction',
            textcoords='offset points',
            size=11,
            bbox=dict(boxstyle="round", fc=(0.7, 0.7, 0.7), ec="none")
        )
for s, l in series:
    plot_series(s, 'chamber_temperature_K', l)
plt.xlabel('Time (s)')
plt.ylabel('$K$')

plt.savefig('./output/r2s_2026/test_day/reduced_flow_1.png', bbox_inches='tight')

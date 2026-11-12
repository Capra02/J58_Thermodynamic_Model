import numpy as np
import matplotlib.pyplot as plt
import os
from import_compressor_map import import_compressor_map
from import_turbine_map import import_turbine_map

# Get the directory where this script is located
script_dir = os.path.dirname(os.path.abspath(__file__))

# Compressor Map
filename = os.path.join(script_dir, 'CompressorMap.txt')
N_Design = 1
Beta_Design = 0.6
N_cycle_design = 19535
massflow_cycle_design = 139.4
p_ratio_cycle_design = 25
efficiency_cycle_design = 0.88
N, mf_func, pr_func, ef_func, surge = import_compressor_map(
    filename, N_Design, Beta_Design,
    massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design
)

# Turbine Map
filename = os.path.join(script_dir, 'TurbineMap.txt')
N_Design = 1
Beta_Design = 0.5
N_cycle_design = 8166
massflow_cycle_design = 13.98
p_ratio_cycle_design = 1 / 0.2465
efficiency_cycle_design = 0.89
N, mf_func, pr_func, ef_func = import_turbine_map(
    filename, N_Design, Beta_Design,
    massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design
)

# Test grid
N_test = np.linspace(np.min(N), np.max(N), 11)
B_test = np.linspace(0, 1, 51)
mfs = np.zeros((11, 51))
prs = np.zeros((11, 51))

plt.figure()
for i in range(len(N_test)):
    for j in range(len(B_test)):
        mfs[i, j] = mf_func(N_test[i], B_test[j])
        prs[i, j] = pr_func(N_test[i], B_test[j])
    plt.plot(mfs[i, :] * N_test[i], prs[i, :], 'k')

plt.show()

"""
Python conversion of Import_Turbine_Map.m
Imports and processes turbine map data from TurbineMap.txt
"""

import numpy as np
from gridded_interpolant import GriddedInterpolant


def import_turbine_map(filename, N_Design, Beta_Design,
                       massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design):
    """
    Import turbine map data from text file and return scaled interpolating functions.
    
    This is a direct conversion of the MATLAB Import_Turbine_Map function.
    
    Parameters:
        filename: Path to the turbine map text file
        N_Design: Design corrected speed (typically 1)
        Beta_Design: Design beta value (typically 0.5)
        massflow_cycle_design: Design mass flow
        p_ratio_cycle_design: Design pressure ratio (inverse for turbine)
        efficiency_cycle_design: Design efficiency
    
    Returns:
        N: Array of corrected rotational speeds
        mf_func: Function for mass flow interpolation (callable as mf_func(N, Beta))
        pr_func: Function for pressure ratio interpolation (callable as pr_func(N, Beta))
        ef_func: Function for efficiency interpolation (callable as ef_func(N, Beta))
    """
    # Read the file
    with open(filename, 'r') as f:
        data = f.read().split()
    
    # Find indices for section markers
    index_mf = None
    index_ef = None
    index_pr = []
    
    for i, token in enumerate(data):
        if token == 'Flow':
            index_mf = i + 1
        elif token == 'Efficiency':
            index_ef = i + 1
        elif token == 'Ratio':
            index_pr.append(i + 1)
    
    # Extract number of data points
    Num_data = float(data[index_mf])
    Num_Ncor = int(round(Num_data)) - 1
    Num_Beta = int((Num_data - round(Num_data)) * 1000)
    
    # Extract number of pressure ratio data points
    Num_data_pr = float(data[index_pr[0]])
    Num_Ncor_pr = int(round(Num_data_pr)) - 1
    Num_Beta_pr = int((Num_data_pr - round(Num_data_pr)) * 1000) - 1
    
    # Calculate data indices
    massflow_start = index_mf + Num_Beta
    massflow_end = massflow_start + Num_Ncor * Num_Beta
    
    efficiency_start = index_ef + Num_Beta
    efficiency_end = efficiency_start + Num_Ncor * Num_Beta
    
    min_pressure_start = index_pr[0] + Num_Beta_pr + 2
    min_pressure_end = min_pressure_start + Num_Beta_pr
    
    max_pressure_start = index_pr[1] + Num_Beta_pr + 2
    max_pressure_end = max_pressure_start + Num_Beta_pr
    
    # Extract data
    massflow = np.array([float(data[i]) for i in range(massflow_start, massflow_end)])
    efficiency = np.array([float(data[i]) for i in range(efficiency_start, efficiency_end)])
    min_p_ratio = np.array([float(data[i]) for i in range(min_pressure_start, min_pressure_end)])
    max_p_ratio = np.array([float(data[i]) for i in range(max_pressure_start, max_pressure_end)])
    
    # Reshape data
    massflow = massflow.reshape(-1, Num_Ncor).T
    efficiency = efficiency.reshape(-1, Num_Ncor).T
    
    # Extract N (first column) and remove it from data arrays
    N = massflow[:, 0]
    massflow = massflow[:, 1:]
    efficiency = efficiency[:, 1:]
    
    # Create Beta array
    Beta = np.linspace(0, 1, Num_Beta - 1)
    
    # Build pressure ratio matrix
    # Note: min_p_ratio and max_p_ratio have Num_Ncor_pr elements
    # but we need to create a matrix with Num_Ncor rows
    # In MATLAB, Num_Ncor_pr is used for the pressure ratio data
    p_ratio = np.zeros((Num_Ncor, Num_Beta - 1))
    for i in range(Num_Ncor):
        # Use modulo to handle case where Num_Ncor_pr < Num_Ncor
        idx = i % len(min_p_ratio)
        p_ratio[i, :] = np.linspace(min_p_ratio[idx], max_p_ratio[idx], Num_Beta - 1)
    
    # Create interpolation functions (first pass)
    mf_func = GriddedInterpolant(N, Beta, massflow)
    ef_func = GriddedInterpolant(N, Beta, efficiency)
    pr_func = GriddedInterpolant(N, Beta, p_ratio)
    
    # Get design point values from the map
    massflow_map_design = mf_func(N_Design, Beta_Design)
    efficiency_map_design = ef_func(N_Design, Beta_Design)
    p_ratio_map_design = pr_func(N_Design, Beta_Design)
    
    # Scale the map to design conditions
    massflow = massflow / massflow_map_design * massflow_cycle_design
    efficiency = efficiency / efficiency_map_design * efficiency_cycle_design
    p_ratio = (p_ratio - 1) / (p_ratio_map_design - 1) * (p_ratio_cycle_design - 1) + 1
    
    # Create new interpolation functions with scaled data
    mf_func = GriddedInterpolant(N, Beta, massflow)
    ef_func = GriddedInterpolant(N, Beta, efficiency)
    pr_func = GriddedInterpolant(N, Beta, p_ratio)
    
    return N, mf_func, pr_func, ef_func

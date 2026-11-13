"""
Python conversion of Import_Compressor_Map.m
Imports and processes compressor map data from CompressorMap.txt
"""

import numpy as np
from gridded_interpolant import GriddedInterpolant


def import_compressor_map(filename, N_Design, Beta_Design,
                          massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design):
    """
    Import compressor map data from text file and return scaled interpolating functions.
    
    This is a direct conversion of the MATLAB Import_Compressor_Map function.
    
    Parameters:
        filename: Path to the compressor map text file
        N_Design: Design corrected speed (typically 1)
        Beta_Design: Design beta value (typically 0.6)
        massflow_cycle_design: Design mass flow
        p_ratio_cycle_design: Design pressure ratio
        efficiency_cycle_design: Design efficiency
    
    Returns:
        N: Array of corrected rotational speeds
        mf_func: Function for mass flow interpolation (callable as mf_func(N, Beta))
        pr_func: Function for pressure ratio interpolation (callable as pr_func(N, Beta))
        ef_func: Function for efficiency interpolation (callable as ef_func(N, Beta))
        surge: 2D array of surge line data (mass flow, pressure ratio)
    """
    # Read the file
    with open(filename, 'r') as f:
        data = f.read().split()
    
    # Find indices for section markers
    index_mf = None
    index_ef = None
    index_pr = None
    index_surge = None
    
    for i, token in enumerate(data):
        if token == 'Flow':
            index_mf = i + 1
        elif token == 'Efficiency':
            index_ef = i + 1
        elif token == 'Ratio':
            index_pr = i + 1
        elif token == 'Line':
            index_surge = i + 1
    
    # Extract number of data points
    Num_data = float(data[index_mf])
    Num_Ncor = int(round(Num_data)) - 1
    Num_Beta = int((Num_data - round(Num_data)) * 1000)
    
    # Extract number of surge data points
    Num_surge = float(data[index_surge])
    Num_surge_line = int(round(Num_surge))
    Num_Beta_surge = int((Num_surge - round(Num_surge)) * 1000)
    
    # Calculate data indices
    massflow_start = index_mf + Num_Beta
    massflow_end = massflow_start + Num_Ncor * Num_Beta
    
    efficiency_start = index_ef + Num_Beta
    efficiency_end = efficiency_start + Num_Ncor * Num_Beta
    
    pr_start = index_pr + Num_Beta
    pr_end = pr_start + Num_Ncor * Num_Beta
    
    surge_start = index_surge
    surge_end = surge_start + Num_surge_line * Num_Beta_surge
    
    # Extract data
    massflow = np.array([float(data[i]) for i in range(massflow_start, massflow_end)])
    efficiency = np.array([float(data[i]) for i in range(efficiency_start, efficiency_end)])
    p_ratio = np.array([float(data[i]) for i in range(pr_start, pr_end)])
    surge = np.array([float(data[i]) for i in range(surge_start, surge_end)])
    
    # Reshape data
    massflow = massflow.reshape(-1, Num_Ncor).T
    efficiency = efficiency.reshape(-1, Num_Ncor).T
    p_ratio = p_ratio.reshape(-1, Num_Ncor).T
    surge = surge.reshape(-1, Num_surge_line).T
    
    # Extract N (first column) and remove it from data arrays
    N = massflow[:, 0]
    massflow = massflow[:, 1:]
    efficiency = efficiency[:, 1:]
    p_ratio = p_ratio[:, 1:]
    surge = surge[:, 1:]
    
    # Create Beta array
    Beta = np.linspace(0, 1, Num_Beta - 1)
    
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
    
    # Scale surge line
    surge[0, :] = surge[0, :] / massflow_map_design * massflow_cycle_design
    surge[1, :] = (surge[1, :] - 1) / (p_ratio_map_design - 1) * (p_ratio_cycle_design - 1) + 1
    
    # Create new interpolation functions with scaled data
    mf_func = GriddedInterpolant(N, Beta, massflow)
    ef_func = GriddedInterpolant(N, Beta, efficiency)
    pr_func = GriddedInterpolant(N, Beta, p_ratio)
    
    return N, mf_func, pr_func, ef_func, surge

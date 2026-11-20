"""
Compressor Map Import and Processing Module

This module provides functions to import, process, and visualize compressor map data
from a text file in the specific format used by the original MATLAB script.

The expected file format contains markers:
- 'Flow' followed by a number encoding Num_Ncor and Num_Beta
- 'Efficiency' followed by similar encoding
- 'Ratio' followed by similar encoding  
- 'Line' followed by surge line data encoding

Usage:
    from compressor_map_import import import_compressor_map, plot_compressor_map, plot_scaled_compressor_map
    
    # Import and process data
    result = import_compressor_map('CompressorMap.txt')
    
    # Plot original map
    plot_compressor_map(result)
    
    # Plot scaled map
    plot_scaled_compressor_map(result)
    
    # Use interpolation functions
    mf_interp = result['mf_func']
    mf_value = mf_interp(N_value, Beta_value)
"""

import numpy as np
import matplotlib.pyplot as plt
from typing import Dict, Any, Tuple, Callable
from scipy.interpolate import RectBivariateSpline


def import_compressor_map(filepath: str = 'CompressorMap.txt') -> Dict[str, Any]:
    """
    Import and process compressor map data from a text file.
    
    Args:
        filepath: Path to the compressor map text file
        
    Returns:
        Dictionary containing all processed data including:
        - N: Array of normalized speed values
        - Beta: Array of beta parameter values
        - massflow, efficiency, p_ratio: 2D arrays of map data (Num_Ncor x Num_Beta-1)
        - surge: 2D array of surge line data
        - mf_func, ef_func, pr_func: Interpolation functions for massflow, efficiency, p_ratio
        - *map_design: Design point values from the map
        - *cycle_design: Target design point values for scaling
        - *_scaled: Scaled versions of the map data
        
    Raises:
        ValueError: If required markers are not found in the file
        IndexError: If data structure doesn't match expected format
    """
    # Read the file
    with open(filepath, 'r') as f:
        data = f.read().split()
    
    # Find indices of marker tokens
    index_mf = index_ef = index_pr = index_surge = None
    for i, item in enumerate(data):
        if item == 'Flow':
            index_mf = i + 1
        elif item == 'Efficiency':
            index_ef = i + 1
        elif item == 'Ratio':
            index_pr = i + 1
        elif item == 'Line':
            index_surge = i + 1
    
    # Validate that all markers were found
    if None in (index_mf, index_ef, index_pr, index_surge):
        missing = []
        if index_mf is None:
            missing.append('Flow')
        if index_ef is None:
            missing.append('Efficiency')
        if index_pr is None:
            missing.append('Ratio')
        if index_surge is None:
            missing.append('Line')
        raise ValueError(f"Markers not found in file: {', '.join(missing)}")
    
    # Extract number of data points from markers
    # Num_data encodes: Num_Ncor = round(Num_data) - 1, Num_Beta = (Num_data - round(Num_data)) * 1000
    Num_data = float(data[index_mf])
    Num_Ncor = int(round(Num_data)) - 1
    Num_Beta = int((Num_data - round(Num_data)) * 1000)
    
    Num_surge = float(data[index_surge])
    Num_surge_line = int(round(Num_surge))
    Num_Beta_surge = int((Num_surge - round(Num_surge)) * 1000)
    
    # Calculate data indices
    massflow_start = index_mf + Num_Beta
    massflow_end = massflow_start + Num_Ncor * Num_Beta - 1
    efficiency_start = index_ef + Num_Beta
    efficiency_end = efficiency_start + Num_Ncor * Num_Beta - 1
    pr_start = index_pr + Num_Beta
    pr_end = pr_start + Num_Ncor * Num_Beta - 1
    surge_start = index_surge
    surge_end = index_surge + Num_surge_line * Num_Beta_surge - 1
    
    # Extract data as lists
    massflow_data = [float(data[i]) for i in range(massflow_start, massflow_end + 1)]
    efficiency_data = [float(data[i]) for i in range(efficiency_start, efficiency_end + 1)]
    p_ratio_data = [float(data[i]) for i in range(pr_start, pr_end + 1)]
    surge_data = [float(data[i]) for i in range(surge_start, surge_end + 1)]
    
    # Reshape into 2D arrays
    massflow_2d = np.array(massflow_data).reshape(Num_Beta, Num_Ncor).T
    efficiency_2d = np.array(efficiency_data).reshape(Num_Beta, Num_Ncor).T
    p_ratio_2d = np.array(p_ratio_data).reshape(Num_Beta, Num_Ncor).T
    surge_2d = np.array(surge_data).reshape(Num_Beta_surge, Num_surge_line).T
    
    # Extract N (first column) and remove it from data arrays
    N = massflow_2d[:, 0]
    massflow = massflow_2d[:, 1:]
    efficiency = efficiency_2d[:, 1:]
    p_ratio = p_ratio_2d[:, 1:]
    surge = surge_2d[:, 1:]
    
    # Calculate Beta values
    Beta = np.linspace(0, 1, Num_Beta - 1)
    
    # Find design point indices
    N_des = 1
    index_N_design_arr = np.where(np.abs(N - N_des) < 1e-10)[0]
    if len(index_N_design_arr) > 0:
        index_N_design = index_N_design_arr[0]
    else:
        index_N_design = 0
    
    # index_Beta_design is hardcoded to 13 as in the original MATLAB code
    # TODO: This should be calculated based on Beta_Design = 0.6
    index_Beta_design = 13
    
    # Extract design point values from map
    massflow_map_design = massflow[index_N_design, index_Beta_design]
    efficiency_map_design = efficiency[index_N_design, index_Beta_design]
    p_ratio_map_design = p_ratio[index_N_design, index_Beta_design]
    
    # Create interpolation functions (using original, unscaled data)
    # Equivalent to MATLAB's griddedInterpolant(N_matrix, B_matrix, data)
    # where N_matrix = repmat(N, 1, size(massflow,2))
    #       B_matrix = repmat(Beta, size(massflow,1), 1)
    mf_func = RectBivariateSpline(N, Beta, massflow, kx=1, ky=1)
    ef_func = RectBivariateSpline(N, Beta, efficiency, kx=1, ky=1)
    pr_func = RectBivariateSpline(N, Beta, p_ratio, kx=1, ky=1)
    
    # Target design point values for scaling
    massflow_cycle_design = 51
    efficiency_cycle_design = 0.88
    p_ratio_cycle_design = 25
    
    # Scale the map data
    massflow_scaled = massflow / massflow_map_design * massflow_cycle_design
    efficiency_scaled = efficiency / efficiency_map_design * efficiency_cycle_design
    p_ratio_scaled = (p_ratio - 1) / (p_ratio_map_design - 1) * (p_ratio_cycle_design - 1) + 1
    
    # Scale surge line
    surge_scaled = surge.copy()
    surge_scaled[0, :] = surge[0, :] / massflow_map_design * massflow_cycle_design
    surge_scaled[1, :] = (surge[1, :] - 1) / (p_ratio_map_design - 1) * (p_ratio_cycle_design - 1) + 1
    
    # Return all data in a dictionary
    return {
        # Raw data
        'N': N,
        'Beta': Beta,
        'massflow': massflow,
        'efficiency': efficiency,
        'p_ratio': p_ratio,
        'surge': surge,
        
        # Metadata
        'Num_Ncor': Num_Ncor,
        'Num_Beta': Num_Beta,
        'Num_surge_line': Num_surge_line,
        'Num_Beta_surge': Num_Beta_surge,
        
        # Interpolation functions (for original, unscaled data)
        'mf_func': mf_func,
        'ef_func': ef_func,
        'pr_func': pr_func,
        
        # Design points from map
        'massflow_map_design': massflow_map_design,
        'efficiency_map_design': efficiency_map_design,
        'p_ratio_map_design': p_ratio_map_design,
        'index_N_design': index_N_design,
        'index_Beta_design': index_Beta_design,
        
        # Target design points
        'massflow_cycle_design': massflow_cycle_design,
        'efficiency_cycle_design': efficiency_cycle_design,
        'p_ratio_cycle_design': p_ratio_cycle_design,
        
        # Scaled data
        'massflow_scaled': massflow_scaled,
        'efficiency_scaled': efficiency_scaled,
        'p_ratio_scaled': p_ratio_scaled,
        'surge_scaled': surge_scaled,
    }


def plot_compressor_map(result: Dict[str, Any], figsize: Tuple[int, int] = (10, 6)) -> None:
    """
    Plot the original compressor map.
    
    Args:
        result: Dictionary returned by import_compressor_map
        figsize: Figure size as (width, height)
    """
    fig, ax = plt.subplots(figsize=figsize)
    
    Num_Ncor = result['Num_Ncor']
    massflow = result['massflow']
    p_ratio = result['p_ratio']
    efficiency = result['efficiency']
    surge = result['surge']
    
    # Plot constant N lines (speed lines)
    for i in range(Num_Ncor):
        ax.plot(massflow[i, :], p_ratio[i, :], 'k-')
    
    # Plot efficiency contours
    CS = ax.contour(massflow, p_ratio, efficiency, levels=10, colors='k', linestyles='dashed')
    ax.clabel(CS, inline=True, fontsize=8, fmt='%.2f')
    
    # Plot surge line
    ax.plot(surge[0, :], surge[1, :], 'r-', linewidth=1.5, label='Surge Line')
    
    # Plot design point from map
    massflow_map_design = result['massflow_map_design']
    p_ratio_map_design = result['p_ratio_map_design']
    efficiency_map_design = result['efficiency_map_design']
    ax.scatter([massflow_map_design], [p_ratio_map_design], 
               s=efficiency_map_design*100, c='k', marker='o', label='Map Design Point')
    
    ax.set_xlabel('Mass Flow')
    ax.set_ylabel('Pressure Ratio')
    ax.set_title('Compressor Map (Original)')
    ax.grid(True)
    ax.legend()
    
    plt.tight_layout()


def plot_scaled_compressor_map(result: Dict[str, Any], figsize: Tuple[int, int] = (10, 6)) -> None:
    """
    Plot the scaled compressor map.
    
    Args:
        result: Dictionary returned by import_compressor_map
        figsize: Figure size as (width, height)
    """
    fig, ax = plt.subplots(figsize=figsize)
    
    Num_Ncor = result['Num_Ncor']
    massflow = result['massflow_scaled']
    p_ratio = result['p_ratio_scaled']
    efficiency = result['efficiency_scaled']
    surge = result['surge_scaled']
    
    # Plot constant N lines (speed lines)
    for i in range(Num_Ncor):
        ax.plot(massflow[i, :], p_ratio[i, :], 'k-')
    
    # Plot efficiency contours
    CS = ax.contour(massflow, p_ratio, efficiency, levels=10, colors='k', linestyles='dashed')
    ax.clabel(CS, inline=True, fontsize=8, fmt='%.2f')
    
    # Plot surge line
    ax.plot(surge[0, :], surge[1, :], 'r-', linewidth=1.5, label='Surge Line')
    
    # Plot target design point
    massflow_cycle_design = result['massflow_cycle_design']
    p_ratio_cycle_design = result['p_ratio_cycle_design']
    efficiency_cycle_design = result['efficiency_cycle_design']
    ax.scatter([massflow_cycle_design], [p_ratio_cycle_design], 
               s=efficiency_cycle_design*100, c='k', marker='o', label='Target Design Point')
    
    ax.set_xlabel('Mass Flow (scaled)')
    ax.set_ylabel('Pressure Ratio (scaled)')
    ax.set_title('Compressor Map (Scaled)')
    ax.grid(True)
    ax.legend()
    
    plt.tight_layout()


def main(filepath: str = 'CompressorMap.txt') -> None:
    """
    Main function that imports data and creates both plots.
    
    Args:
        filepath: Path to the compressor map text file
    """
    result = import_compressor_map(filepath)
    
    plt.figure(1)
    plot_compressor_map(result)
    
    plt.figure(2)
    plot_scaled_compressor_map(result)
    
    plt.show()


if __name__ == '__main__':
    main()

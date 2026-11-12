"""
Python conversion of Compressore_Map.m
Imports and processes compressor map data from CompressorMap.txt

This script is a direct conversion of the MATLAB code to Python.
It reads the compressor map data file, extracts mass flow, efficiency, and
pressure ratio data, and can scale the map to design conditions.
"""

import numpy as np
import os


def import_compressor_map(filename=None):
    """
    Import compressor map data from text file.
    
    This is a direct conversion of the MATLAB code.
    The file format expects sections marked with 'Flow', 'Efficiency', 'Ratio', 'Line'
    or 'Mass Flow', 'Pressure Ratio', 'Surge Line'.
    
    Returns:
        N: array of corrected rotational speeds (Num_Ncor,)
        massflow: 2D array of mass flow rates (Num_Ncor x Num_Beta)
        efficiency: 2D array of efficiency values (Num_Ncor x Num_Beta)
        p_ratio: 2D array of pressure ratio values (Num_Ncor x Num_Beta)
        surge: 2D array of surge line data (Num_surge_line x Num_Beta_surge)
        Num_Ncor: number of corrected speed points
        Num_Beta: number of beta points
    """
    # If filename is not provided, use the default path relative to this script
    if filename is None:
        script_dir = os.path.dirname(os.path.abspath(__file__))
        filename = os.path.join(script_dir, 'CompressorMap.txt')
    
    # Read the file - equivalent to MATLAB's textscan(fid, '%s')
    with open(filename, 'r') as f:
        data = f.read().split()
    
    # Find indices for section markers
    # MATLAB: for i = 1:size(data,1); switch data{i}; case 'Flow'; index_mf = i+1; ...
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
    
    # Also try compound markers (Mass Flow, Pressure Ratio, Surge Line)
    if index_mf is None:
        for i, token in enumerate(data):
            if token == 'Mass' and i + 1 < len(data) and data[i+1] == 'Flow':
                index_mf = i + 2  # Point to token after 'Flow'
    if index_pr is None:
        for i, token in enumerate(data):
            if token == 'Pressure' and i + 1 < len(data) and data[i+1] == 'Ratio':
                index_pr = i + 2
    if index_surge is None:
        for i, token in enumerate(data):
            if token == 'Surge' and i + 1 < len(data) and data[i+1] == 'Line':
                index_surge = i + 2
    
    # Validate that we found all markers
    if index_mf is None:
        raise ValueError("Cannot find 'Flow' marker in file")
    if index_ef is None:
        raise ValueError("Cannot find 'Efficiency' marker in file")
    if index_pr is None:
        raise ValueError("Cannot find 'Ratio' marker in file")
    if index_surge is None:
        raise ValueError("Cannot find 'Line' marker in file")
    
    # Extract Num_data (the value after the marker)
    # MATLAB: Num_data = str2double(data{index_mf});
    Num_data = float(data[index_mf])
    
    # MATLAB: Num_Ncor = round(Num_data)-1; Num_Beta = int32((Num_data - round(Num_data))*1000);
    Num_Ncor = int(round(Num_data)) - 1
    Num_Beta = int((Num_data - round(Num_data)) * 1000)
    
    # Extract Num_surge
    Num_surge = float(data[index_surge])
    Num_surge_line = int(round(Num_surge))
    Num_Beta_surge = int((Num_surge - round(Num_surge)) * 1000)
    
    # Calculate data indices
    # MATLAB: massflow_start = index_mf + Num_Beta; massflow_end = massflow_start + Num_Ncor * Num_Beta - 1;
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
    # In MATLAB: massflow = reshape(massflow, [], Num_Ncor)';
    # In numpy (row-major), we use reshape(Num_Ncor, Num_Beta) directly
    if len(massflow) > 0:
        massflow = massflow.reshape(Num_Ncor, Num_Beta)
    if len(efficiency) > 0:
        efficiency = efficiency.reshape(Num_Ncor, Num_Beta)
    if len(p_ratio) > 0:
        p_ratio = p_ratio.reshape(Num_Ncor, Num_Beta)
    if len(surge) > 0:
        surge = surge.reshape(Num_surge_line, Num_Beta_surge)
    
    # Extract N (first column) and remove it from data arrays
    # MATLAB: N = massflow(:,1); massflow = massflow(:,2:end);
    if len(massflow) > 0:
        N = massflow[:, 0]
        massflow = massflow[:, 1:]
    else:
        N = np.array([])
    
    if len(efficiency) > 0:
        efficiency = efficiency[:, 1:]
    if len(p_ratio) > 0:
        p_ratio = p_ratio[:, 1:]
    if len(surge) > 0:
        surge = surge[:, 1:]
    
    return N, massflow, efficiency, p_ratio, surge, Num_Ncor, Num_Beta


def plot_original_map(N, massflow, efficiency, p_ratio, surge, Num_Ncor, Num_Beta, script_dir=None):
    """
    Plot the original compressor map - Figure 1.
    
    Returns:
        massflow_map_design, efficiency_map_design, p_ratio_map_design
    """
    try:
        import matplotlib.pyplot as plt
        
        plt.figure(1)
        plt.grid(True)
        plt.hold = True
        
        # Plot constant speed lines
        for i in range(Num_Ncor):
            plt.plot(massflow[i, :], p_ratio[i, :], 'k-')
        
        # Contour plot for efficiency
        CS = plt.contour(massflow, p_ratio, efficiency, levels=10, colors='k', linestyles='dashed')
        plt.clabel(CS, inline=True, fontsize=8)
        
        # Plot surge line
        if surge.size > 0:
            plt.plot(surge[0, :], surge[1, :], 'r-', linewidth=1.5)
        
        # Find design point (N=1, Beta index=13)
        N_des = 1.0
        index_N_design = np.argmin(np.abs(N - N_des))
        index_Beta_design = 13  # From original MATLAB script
        
        massflow_map_design = massflow[index_N_design, index_Beta_design]
        efficiency_map_design = efficiency[index_N_design, index_Beta_design]
        p_ratio_map_design = p_ratio[index_N_design, index_Beta_design]
        
        # Plot design point
        plt.scatter(massflow_map_design, p_ratio_map_design, 
                    s=efficiency_map_design * 100, c='k', alpha=1.0)
        
        plt.xlabel('Mass Flow')
        plt.ylabel('Pressure Ratio')
        plt.title('Compressor Map - Original Data')
        
        # Save figure as PNG in script directory
        if script_dir:
            output_path = os.path.join(script_dir, 'compressor_map_original.png')
            plt.savefig(output_path, dpi=300, bbox_inches='tight')
            print(f"Saved original map to: {output_path}")
        
        return massflow_map_design, efficiency_map_design, p_ratio_map_design
    except ImportError:
        print("Matplotlib not available. Skipping plotting.")
        # Calculate design point without plotting
        N_des = 1.0
        index_N_design = np.argmin(np.abs(N - N_des))
        index_Beta_design = 13
        massflow_map_design = massflow[index_N_design, index_Beta_design]
        efficiency_map_design = efficiency[index_N_design, index_Beta_design]
        p_ratio_map_design = p_ratio[index_N_design, index_Beta_design]
        return massflow_map_design, efficiency_map_design, p_ratio_map_design


def scale_compressor_map(massflow, efficiency, p_ratio, surge,
                         massflow_map_design, efficiency_map_design, p_ratio_map_design,
                         massflow_cycle_design=51, efficiency_cycle_design=0.88, p_ratio_cycle_design=25):
    """Scale the compressor map to design conditions."""
    # Scale mass flow
    massflow_scaled = massflow / massflow_map_design * massflow_cycle_design
    
    # Scale efficiency
    efficiency_scaled = efficiency / efficiency_map_design * efficiency_cycle_design
    
    # Scale pressure ratio
    p_ratio_scaled = (p_ratio - 1) / (p_ratio_map_design - 1) * (p_ratio_cycle_design - 1) + 1
    
    # Scale surge line (surge has shape: 2 x N, row 0 = mass flow, row 1 = pressure ratio)
    surge_scaled = surge.copy()
    if surge.size > 0:
        surge_scaled[0, :] = surge[0, :] / massflow_map_design * massflow_cycle_design
        surge_scaled[1, :] = (surge[1, :] - 1) / (p_ratio_map_design - 1) * (p_ratio_cycle_design - 1) + 1
    
    return massflow_scaled, efficiency_scaled, p_ratio_scaled, surge_scaled


def plot_scaled_map(massflow_scaled, efficiency_scaled, p_ratio_scaled, surge_scaled,
                    massflow_cycle_design=51, efficiency_cycle_design=0.88, p_ratio_cycle_design=25,
                    script_dir=None):
    """Plot the scaled compressor map - Figure 2."""
    try:
        import matplotlib.pyplot as plt
        
        plt.figure(2)
        plt.grid(True)
        plt.hold = True
        
        for i in range(massflow_scaled.shape[0]):
            plt.plot(massflow_scaled[i, :], p_ratio_scaled[i, :], 'k-')
        
        # Contour plot for efficiency
        CS = plt.contour(massflow_scaled, p_ratio_scaled, efficiency_scaled, levels=10, colors='k', linestyles='dashed')
        plt.clabel(CS, inline=True, fontsize=8)
        
        # Plot surge line (surge_scaled has shape: 2 x N, row 0 = mass flow, row 1 = pressure ratio)
        if surge_scaled.size > 0:
            plt.plot(surge_scaled[0, :], surge_scaled[1, :], 'r-', linewidth=1.5)
        
        # Plot design point
        plt.scatter(massflow_cycle_design, p_ratio_cycle_design, 
                    s=efficiency_cycle_design * 100, c='k', alpha=1.0)
        
        plt.xlabel('Mass Flow (scaled)')
        plt.ylabel('Pressure Ratio (scaled)')
        plt.title('Compressor Map - Scaled to Design Conditions')
        
        # Save figure as PNG in script directory
        if script_dir:
            output_path = os.path.join(script_dir, 'compressor_map_scaled.png')
            plt.savefig(output_path, dpi=300, bbox_inches='tight')
            print(f"Saved scaled map to: {output_path}")
        
        plt.show()
    except ImportError:
        print("Matplotlib not available. Cannot plot scaled map.")


def main():
    """Main function."""
    # Get script directory for saving output files
    script_dir = os.path.dirname(os.path.abspath(__file__))
    
    # Import data
    N, massflow, efficiency, p_ratio, surge, Num_Ncor, Num_Beta = import_compressor_map()
    
    print(f"Compressor map imported successfully:")
    print(f"  Num_Ncor (number of speed points): {Num_Ncor}")
    print(f"  Num_Beta (number of beta points): {Num_Beta}")
    print(f"  N values: {N}")
    print(f"  Mass flow shape: {massflow.shape}")
    print(f"  Efficiency shape: {efficiency.shape}")
    print(f"  Pressure ratio shape: {p_ratio.shape}")
    print(f"  Surge line shape: {surge.shape}")
    
    # Sample data
    print(f"\nSample data:")
    print(f"  Mass flow (first row, first 5): {massflow[0, :5]}")
    print(f"  Efficiency (first row, first 5): {efficiency[0, :5]}")
    print(f"  Pressure ratio (first row, first 5): {p_ratio[0, :5]}")
    if surge.size > 0:
        print(f"  Surge line (first row, first 5): {surge[0, :5]}")
    
    # Find design point and plot original map
    massflow_map_design, efficiency_map_design, p_ratio_map_design = plot_original_map(
        N, massflow, efficiency, p_ratio, surge, Num_Ncor, Num_Beta, script_dir
    )
    
    print(f"\nDesign point from map (N=1, Beta index=13):")
    print(f"  Mass flow: {massflow_map_design}")
    print(f"  Efficiency: {efficiency_map_design}")
    print(f"  Pressure ratio: {p_ratio_map_design}")
    
    # Scale map to design conditions
    massflow_scaled, efficiency_scaled, p_ratio_scaled, surge_scaled = scale_compressor_map(
        massflow, efficiency, p_ratio, surge,
        massflow_map_design, efficiency_map_design, p_ratio_map_design
    )
    
    print(f"\nScaled map:")
    print(f"  Mass flow scaled shape: {massflow_scaled.shape}")
    print(f"  Efficiency scaled shape: {efficiency_scaled.shape}")
    print(f"  Pressure ratio scaled shape: {p_ratio_scaled.shape}")
    if surge_scaled.size > 0:
        print(f"  Surge line scaled shape: {surge_scaled.shape}")
    
    # Plot scaled map
    plot_scaled_map(massflow_scaled, efficiency_scaled, p_ratio_scaled, surge_scaled, script_dir=script_dir)
    
    return {
        'N': N,
        'massflow': massflow,
        'efficiency': efficiency,
        'p_ratio': p_ratio,
        'surge': surge,
        'massflow_scaled': massflow_scaled,
        'efficiency_scaled': efficiency_scaled,
        'p_ratio_scaled': p_ratio_scaled,
        'surge_scaled': surge_scaled,
        'design_point': {
            'massflow': massflow_map_design,
            'efficiency': efficiency_map_design,
            'pressure_ratio': p_ratio_map_design
        }
    }


if __name__ == '__main__':
    results = main()
    if results:
        print("\nCompressor map import and scaling complete.")

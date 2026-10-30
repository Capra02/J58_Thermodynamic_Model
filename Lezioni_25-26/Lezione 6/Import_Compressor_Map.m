function [N, mf_func, pr_func, ef_func, surge] = Import_Compressor_Map(filename, N_Design, Beta_Design, ...
    massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design)

%% Lettura del file
fid = fopen(filename,'r');
data = textscan(fid,'%s');
data = data{1};
fclose(fid);

%% Aggiornamento dei dati importati
for i = 1:size(data,1)
    switch data{i}
        case 'Flow'
            index_mf = i+1;
        case 'Efficiency'
            index_ef = i+1;
        case 'Ratio'
            index_pr = i+1;     
        case 'Line'
            index_surge = i+1;
    end
end

% numero di dati della mappa
Num_data = str2double(data{index_mf});
Num_Ncor = round(Num_data)-1;
Num_Beta = int32((Num_data - round(Num_data))*1000);

% numero di dati della linea di surge
Num_surge = str2double(data{index_surge});
Num_surge_line = round(Num_surge);
Num_Beta_surge = int32((Num_surge - round(Num_surge))*1000);

% Calcolo degli indici dei dati
massflow_start = index_mf + Num_Beta;
massflow_end = massflow_start + Num_Ncor * Num_Beta - 1;
efficiency_start = index_ef + Num_Beta;
efficiency_end = efficiency_start + Num_Ncor * Num_Beta - 1;
pr_start = index_pr + Num_Beta;
pr_end = pr_start + Num_Ncor * Num_Beta - 1;
surge_start = index_surge;
surge_end = index_surge + Num_surge_line * Num_Beta_surge - 1;

% Estrazione dei dati
massflow = str2double(data(massflow_start:massflow_end));
efficiency = str2double(data(efficiency_start:efficiency_end));
p_ratio = str2double(data(pr_start:pr_end));
surge = str2double(data(surge_start:surge_end));

% Formattazione dei dati
massflow = reshape(massflow, [], Num_Ncor)';
efficiency = reshape(efficiency, [], Num_Ncor)';
p_ratio = reshape(p_ratio, [], Num_Ncor)';
surge = reshape(surge, [], Num_surge_line)';

% formato finale dei dati
N = massflow(:,1);
massflow = massflow(:,2:end);
efficiency = efficiency(:,2:end);
p_ratio = p_ratio(:,2:end);
surge = surge(:,2:end);

%% Interpolare la mappa

Beta = linspace(0,1,Num_Beta-1);
N_matrix = repmat(N, 1, size(massflow,2));
B_matrix = repmat(Beta, size(massflow,1), 1);

mf_func = griddedInterpolant(N_matrix, B_matrix, massflow);
ef_func = griddedInterpolant(N_matrix, B_matrix, efficiency);
pr_func = griddedInterpolant(N_matrix, B_matrix, p_ratio);

massflow_map_design = mf_func(N_Design, Beta_Design);
efficiency_map_design = ef_func(N_Design, Beta_Design);
p_ratio_map_design = pr_func(N_Design, Beta_Design);

%% Scala della mappa

massflow = massflow/massflow_map_design * massflow_cycle_design;
efficiency = efficiency/efficiency_map_design * efficiency_cycle_design;
p_ratio = (p_ratio-1)/(p_ratio_map_design-1)*(p_ratio_cycle_design-1)+1;

surge(1,:) = surge(1,:)/massflow_map_design * massflow_cycle_design;
surge(2,:) = (surge(2,:)-1)/(p_ratio_map_design-1)*(p_ratio_cycle_design-1)+1;

%% Nuova interpolazione 

mf_func = griddedInterpolant(N_matrix, B_matrix, massflow);
ef_func = griddedInterpolant(N_matrix, B_matrix, efficiency);
pr_func = griddedInterpolant(N_matrix, B_matrix, p_ratio);
end 

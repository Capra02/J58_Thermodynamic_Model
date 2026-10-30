function [N, mf_func, pr_func, ef_func] = Import_Turbine_Map(filename, N_Design, Beta_Design, ...
    massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design)

%% Lettura del file
fid = fopen(filename,'r');
data = textscan(fid,'%s');
data = data{1};
fclose(fid);

%% Aggiornamento dei dati importati
index_pr = [];
for i = 1:size(data,1)
    switch data{i}
        case 'Flow'
            index_mf = i+1;
        case 'Efficiency'
            index_ef = i+1;
        case 'Ratio'
            index_pr = [index_pr, i+1];     
    end
end

% numero di dati della mappa
Num_data = str2double(data{index_mf});
Num_Ncor = round(Num_data)-1;
Num_Beta = int32((Num_data - round(Num_data))*1000);

% numero di dati del pressure ratio
Num_data_pr = str2double(data{index_pr(1)});
Num_Ncor_pr = round(Num_data_pr)-1;
Num_Beta_pr = int32((Num_data_pr - round(Num_data_pr))*1000)-1;

% Calcolo degli indici dei dati
massflow_start = index_mf + Num_Beta;
massflow_end = massflow_start + Num_Ncor * Num_Beta - 1;
efficiency_start = index_ef + Num_Beta;
efficiency_end = efficiency_start + Num_Ncor * Num_Beta - 1;

min_pressure_start = index_pr(1) + Num_Beta_pr + 2;
min_pressure_end= min_pressure_start + Num_Beta_pr - 1;
max_pressure_start = index_pr(2) + Num_Beta_pr + 2;
max_pressure_end= max_pressure_start + Num_Beta_pr - 1;

% Estrazione dei dati
massflow = str2double(data(massflow_start:massflow_end));
efficiency = str2double(data(efficiency_start:efficiency_end));
min_p_ratio = str2double(data(min_pressure_start:min_pressure_end));
max_p_ratio = str2double(data(max_pressure_start:max_pressure_end));

% Formattazione dei dati
massflow = reshape(massflow, [], Num_Ncor)';
efficiency = reshape(efficiency, [], Num_Ncor)';

% formato finale dei dati
N = massflow(:,1);
massflow = massflow(:,2:end);
efficiency = efficiency(:,2:end);
p_ratio = massflow*0;
for i = 1:Num_Ncor
   p_ratio(i,:) = linspace( min_p_ratio(i), max_p_ratio(i), Num_Beta-1);
end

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

%% Nuova interpolazione 

mf_func = griddedInterpolant(N_matrix, B_matrix, massflow);
ef_func = griddedInterpolant(N_matrix, B_matrix, efficiency);
pr_func = griddedInterpolant(N_matrix, B_matrix, p_ratio);
end 

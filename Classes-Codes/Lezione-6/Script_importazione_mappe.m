clear all
close all
clc

filename = 'CompressorMap.txt';
N_Design = 1;
Beta_Design = 0.6;
N_cycle_design = 19535;
massflow_cycle_design = 139.4;
p_ratio_cycle_design = 25;
efficiency_cycle_design = 0.88;
[N, mf_func, pr_func, ef_func, surge] = Import_Compressor_Map(filename, N_Design, Beta_Design, ...
    massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design);

filename = 'TurbineMap.txt';
N_Design = 1;
Beta_Design = 0.5;
N_cycle_design = 8166;
massflow_cycle_design = 13.98;
p_ratio_cycle_design = 1/0.2465;
efficiency_cycle_design = 0.89;
[N, mf_func, pr_func, ef_func] = Import_Turbine_Map(filename, N_Design, Beta_Design, ...
    massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design);

N_test = linspace(min(N), max(N), 11);
B_test = linspace(0,1,51);
mfs = zeros(11,11);
prs = zeros(11,11);
hold on
for i = 1:length(N_test)
    for j = 1:length(B_test)
        mfs(i,j)=mf_func(N_test(i),B_test(j));
        prs(i,j)=pr_func(N_test(i),B_test(j));
    end
    plot(mfs(i,:)*N_test(i), prs(i,:),'k')
end

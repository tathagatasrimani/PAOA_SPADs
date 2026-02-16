clear all
clc
%% ========================================================================
%  Hardware vs Simulation Benchmarking for PAOA on SK Model
%  ========================================================================
%  
%  Author:   Abdelrahman, Abdelrahman
%  Lab:      OPUS Lab, UCSB
%  Date:     October 27, 2025
%  
%  Purpose:
%    This script compares the performance of PAOA (Probabilistic Approximate Optimization
%    Algorithm) implementations between hardware (PgSPADs) and
%    CPU simulation for solving Sherrington-Kirkpatrick (SK) model problems.
%    The analysis focuses on Gompertz-based schedules and evaluates both
%    residual energy and approximation ratios.
%  
%  Inputs:
%    - avg_energy_per_spin_avg_schedule_2p_26_test_instances_gompertz.mat
%    - avg_energy_per_spin_avg_schedule_2p_26_test_instances_tanh.mat
%    - ground_energy_n_26.mat
%    - Final_measurments/SK_50_exps_test_instance_*.mat (hardware measurements)
%  
%  Outputs:
%    - Figure 1: Residual energy comparison (PgSPADs vs CPU)
%    - Figure 2: Approximation ratio comparison (multi-device PAOA vs Gompertz)
%  
%  System Parameters:
%    - System size: n = 26 spins
%    - Maximum QAOA layers: p = 17
%    - Number of experiments per instance: 50
%    - Confidence level: 95% (alpha = 0.05)
%  
%  Notes:
%    - Hardware data represents averaged measurements across 50 experiments
%    - Ground state energies are pre-calculated using exhaustive enumeration
%    - Bootstrap confidence intervals (10,000 samples) are used for error bars
%  Visualization:
%    - Purple triangles: PgSPADs (hardware) results
%    - Red squares: CPU simulation results (Gompertz)
%  ========================================================================
%% Load the pre-computed data
gompertz_data = load("data/figure_3/avg_energy_per_spin_avg_schedule_2p_26_test_instances_gompertz.mat");
gompertz_data = gompertz_data.avg_energy_per_spin_avg_schedule_2p_26;
tanh_data = load("data/figure_3/avg_energy_per_spin_avg_schedule_2p_26_test_instances_tanh.mat");
tanh_data = tanh_data.avg_energy_per_spin_avg_schedule_2p_26;
load("data/figure_3/ground_energy_n_26.mat")
ground_energies = E_average_per_spin;

folder_path = "data/device_measurements";
files_hardware  = dir(fullfile(folder_path, "*.mat"));
num_files = numel(files_hardware);

max_p = 17;
num_instances = num_files;
data_hardware_avg_per_spin = zeros(num_instances, max_p);  

instances_measured = [];
for k = 1:num_files
    name = files_hardware(k).name;
    instance_match = regexp(name, 'SK_50_exps_test_instance_(\d+)\.mat', 'tokens');
    instance = str2double(instance_match{1}); 

    file_path = fullfile(files_hardware(k).folder, name);
    energy_vals = load(file_path);
    data_hardware_avg_per_spin(instance, :) = mean(energy_vals.E,2)';
    instances_measured(k) = instance;
end
instances_measured = sort(instances_measured);


%% ****************************************** Residual Energy *******************************
blue_rgb  = [hex2dec('4E') hex2dec('72') hex2dec('B0')] / 255;
red_rgb   = [hex2dec('C4') hex2dec('4E') hex2dec('52')] / 255;
green_rgb = [hex2dec('55') hex2dec('A8') hex2dec('68')] / 255;
purple_rgb = [hex2dec('81') hex2dec('72') hex2dec('B2')] / 255;


p_means = nan(1, max_p);
p_device_means = nan(1, max_p);

figure(1)
for p = 1:max_p
    
  
    PAOA_AR_gompertz = gompertz_data{p}(instances_measured)'-ground_energies(instances_measured);
    PAOA_AR_gompertz_with_variations = data_hardware_avg_per_spin(instances_measured',p)-ground_energies(instances_measured);
    alpha  = 0.05;                         
   
    
    [pCI_lo, pCI_hi] = bootci(1e4,{@mean, PAOA_AR_gompertz}, 'alpha', alpha, 'type','per');
    [ptanhCI_lo, ptanhCI_hi] = bootci(1e4,{@mean, PAOA_AR_gompertz_with_variations}, 'alpha', alpha, 'type','per');
    p_mean = mean(PAOA_AR_gompertz);
    p_device = mean(PAOA_AR_gompertz_with_variations);
    
   

    p_means(p) = p_mean;
    p_device_means(p) = p_device;
    
   
    p_err = [p_mean - pCI_lo; pCI_hi - p_mean];
    p_device_err = [p_device - ptanhCI_lo; ptanhCI_hi - p_device];
    
    
    errorbar(p, p_device, p_device_err(1), p_device_err(2),'^','color',purple_rgb,'MarkerSize', 15,'CapSize',...
        15, 'MarkerFaceColor', 'none', 'LineWidth',2);
    hold on
    scatter(p, p_device, 200, '^', 'filled', ...
    'MarkerFaceAlpha', 0.4, ...     
    'MarkerFaceColor', purple_rgb);
   
    errorbar(p, p_mean, p_err(1), p_err(2),'s','color',red_rgb,'MarkerSize', 15,'CapSize',....
        15,'MarkerFaceColor','none', 'LineWidth',2);
    
    scatter(p, p_mean, 200, 's', 'filled', ...
    'MarkerFaceAlpha', 0.33, ...      % 33% opacity
    'MarkerFaceColor', red_rgb);


    

end

xlabel("p")
ylabel("<E>/n")
legend("PgSPADs (Gompertz-Gompertz)", "", "CPU (Gompertz-Gompertz)")
xticks([1 3 5 7 9 11 13 15 17]);
xlabel('p');
ylabel('Residual energy at n=26');
ax= gca; ax.FontSize=20; ax.FontName='Arial';
xscale('log')
yscale('log')
xlim([0.8, 20])
ylim([5e-3, 10])

%% ******************************************* Approximation ratio *****************************
blue_rgb  = [hex2dec('4E') hex2dec('72') hex2dec('B0')] / 255;
red_rgb   = [hex2dec('C4') hex2dec('4E') hex2dec('52')] / 255;
green_rgb = [hex2dec('55') hex2dec('A8') hex2dec('68')] / 255;
purple_rgb = [hex2dec('81') hex2dec('72') hex2dec('B2')] / 255;


figure(2)

for p = 1:max_p
    
    PAOA_AR_gompertz = gompertz_data{p}(instances_measured)'./ground_energies(instances_measured);
    PAOA_AR_gompertz_with_variations = data_hardware_avg_per_spin(instances_measured',p)./ground_energies(instances_measured);

    alpha  = 0.05;                        
    
    
    [pCI_lo, pCI_hi] = bootci(1e4,{@mean, PAOA_AR_gompertz}, 'alpha', alpha, 'type','per');
    [pdeviceCI_lo, pdeviceCI_hi] = bootci(1e4,{@mean, PAOA_AR_gompertz_with_variations}, 'alpha', alpha, 'type','per');
    
   
    
    p_mean = mean(PAOA_AR_gompertz);

    p_device_mean = mean(PAOA_AR_gompertz_with_variations);
    
    p_err = [p_mean - pCI_lo; pCI_hi - p_mean];
    p_device_err = [p_device_mean - pdeviceCI_lo; pdeviceCI_hi - p_device_mean];

    
    hold on
    errorbar(p, p_device_mean, p_device_err(1), p_device_err(2),'^','color',purple_rgb,'MarkerSize', 12,'CapSize',....
        15,'MarkerFaceColor','none', 'LineWidth',2);
    
    scatter(p, p_device_mean, 200, '^', 'filled', ...
    'MarkerFaceAlpha', 0.33, ...      
    'MarkerFaceColor', purple_rgb);
    hold on

   
    % 
    hold on
    errorbar(p, p_mean, p_err(1), p_err(2),'s','color',red_rgb,'MarkerSize', 12,'CapSize',....
        15,'MarkerFaceColor','none', 'LineWidth',2);
    
    scatter(p, p_mean, 200, 's', 'filled', ...
    'MarkerFaceAlpha', 0.33, ...      % 33% opacity
    'MarkerFaceColor', red_rgb);


    

end


xlabel("p")
ylabel("<E>/n")
legend("PgSPADs (Gompertz-Gompertz)", "", "CPU (Gompertz-Gompertz)")
xticks([1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17]);
xlim([0, 17.5])
xlabel('p');
ylabel('Approximation Ratio at n=26');
ax= gca; ax.FontSize=20; ax.FontName='Arial';
ylim([0.65, 1])
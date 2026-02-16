clear all
clc
%% ========================================================================
%  PAOA Schedule Extrapolation Analysis for SK Model
%  ========================================================================
%  
%  Author:   Abdelrahman, Abdelrahman
%  Lab:      OPUS Lab, UCSB
%  Date:     Dec 18, 2025
%  
%  Purpose:
%    This script analyzes the performance of PAOA using extrapolated schedules for very deep
%    circuits (up to 100,000 layers). The analysis compares two schedule
%    types:
%    1. Tanh-trained and tanh-inferred schedules
%    2. Tanh-trained and Gompertz-inferred schedules
%    The goal is to evaluate how well trained schedules extrapolate to
%    much larger circuit depths than those used during training.
%  
%  Inputs:
%    - avg_energy_per_spin_avg_schedule_2p_26_trained_tanh_inferred_gompertz_extrapolated_p_300.mat
%    - avg_energy_per_spin_avg_schedule_2p_26_trained_tanh_inferred_tanh_extrapolated_p_300.mat
%    - ground_energy_n_26_300.mat
%  
%  Outputs:
%    - Figure 1: Residual energy vs number of layers (log-log scale)
%    - Figure 2: Approximation ratio vs number of layers (log-linear scale)
%  
%  System Parameters:
%    - System size: n = 26 spins
%    - Number of test instances: 300
%    - Layer depths analyzed: [100, 500, 1000, 5000, 10000, 50000, 100000]
%    - Confidence level: 95% (alpha = 0.05)
%  
%  Notes:
%    - Schedules are trained at small p and extrapolated to very large p
%    - Ground state energies are pre-calculated using exhaustive enumeration
%    - Bootstrap confidence intervals (10,000 samples) are used for error bars
%  
%  Visualization:
%    - Green diamonds: Tanh-trained and tanh-inferred schedules
%    - Red squares: Tanh-trained and Gompertz-inferred schedules
%  
%  ========================================================================
%% loading data
load("data/figure_4/avg_energy_per_spin_avg_schedule_2p_26_trained_tanh_inferred_gompertz_extrapolated_p_300.mat")
tanh_avg = load("data/figure_4/avg_energy_per_spin_avg_schedule_2p_26_trained_tanh_inferred_tanh_extrapolated_p_300.mat");
tanh_avg = tanh_avg.avg_energy_per_spin_avg_schedule_2p_26;
load("data/figure_4/ground_energy_n_26_300.mat")
ground_energies = E_average_per_spin;



%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Residual Energy %%%%%%%%%%%%%%%%%%%%%%%%
blue_rgb  = [hex2dec('4E') hex2dec('72') hex2dec('B0')] / 255;
red_rgb   = [hex2dec('C4') hex2dec('4E') hex2dec('52')] / 255;
green_rgb = [hex2dec('55') hex2dec('A8') hex2dec('68')] / 255;
purple_rgb = [hex2dec('81') hex2dec('72') hex2dec('B2')] / 255;

num_layers_v = [1e2, 5e2, 1e3,5e3, 1e4, 5e4, 1e5];

p_means = nan(1, length(num_layers_v));
p_device_means = nan(1, length(num_layers_v));

figure(1)
for p = 1:length(num_layers_v)
    
    
  

    PAOA_AR_gompertz = avg_energy_per_spin_avg_schedule_2p_26{p}-ground_energies;
    PAOA_AR_tanh = tanh_avg{p}-ground_energies;
    alpha  = 0.05;                        
    
    [pCI_lo, pCI_hi] = bootci(1e4,{@mean, PAOA_AR_gompertz}, 'alpha', alpha, 'type','per');
    [ptanhCI_lo, ptanhCI_hi] = bootci(1e4,{@mean, PAOA_AR_tanh}, 'alpha', alpha, 'type','per');
    
    p_mean = mean(PAOA_AR_gompertz);
    p_tanh_mean = mean(PAOA_AR_tanh);
    
    p_err = [p_mean - pCI_lo; pCI_hi - p_mean];
    p_tanh_err = [p_tanh_mean - ptanhCI_lo; ptanhCI_hi - p_tanh_mean];
    
    
    
    
    errorbar(num_layers_v(p), p_tanh_mean, p_tanh_err(1), p_tanh_err(2),'d','color',green_rgb,'MarkerSize', 15,'CapSize',...
        15, 'MarkerFaceColor', 'none', 'LineWidth',2);
    hold on
    scatter(num_layers_v(p), p_tanh_mean, 200, 'd', 'filled', ...
    'MarkerFaceAlpha', 0.4, ...      
    'MarkerFaceColor', green_rgb);
    
    
    errorbar(num_layers_v(p), p_mean, p_err(1), p_err(2),'s','color',red_rgb,'MarkerSize', 15,'CapSize',....
        15,'MarkerFaceColor','none', 'LineWidth',2);
    
    scatter(num_layers_v(p), p_mean, 200, 's', 'filled', ...
    'MarkerFaceAlpha', 0.33, ...      
    'MarkerFaceColor', red_rgb);


    

end

xlabel("p")
ylabel("<E>/n")
legend("tanh-trained-inferred", "", "trained t" + ...
    "anh & inferred on Gompertz")
xticks([1e2 1e3 1e4 1e5]);
xlabel('p');
xscale('log')
xlim([50 1.5e5])
ylabel('Residual energy');
ax= gca; ax.FontSize=20; ax.FontName='Arial';
ylim([7e-4 2.2e-2])
yscale('log')
hold off
%% ************************************************ Approximation ratio *****************************************

figure(2)
for p = 1:length(num_layers_v)
    
    
  

    PAOA_AR_gompertz = avg_energy_per_spin_avg_schedule_2p_26{p}./ground_energies;
    PAOA_AR_tanh = tanh_avg{p}./ground_energies;
    alpha  = 0.05;         
    
    [pCI_lo, pCI_hi] = bootci(1e4,{@mean, PAOA_AR_gompertz}, 'alpha', alpha, 'type','per');
    [ptanhCI_lo, ptanhCI_hi] = bootci(1e4,{@mean, PAOA_AR_tanh}, 'alpha', alpha, 'type','per');
    
    p_mean = mean(PAOA_AR_gompertz);
    p_tanh_mean = mean(PAOA_AR_tanh);
    
    p_err = [p_mean - pCI_lo; pCI_hi - p_mean];
    p_tanh_err = [p_tanh_mean - ptanhCI_lo; ptanhCI_hi - p_tanh_mean];
    
    
    
    
    errorbar(num_layers_v(p), p_tanh_mean, p_tanh_err(1), p_tanh_err(2),'d','color',green_rgb,'MarkerSize', 15,'CapSize',...
        15, 'MarkerFaceColor', 'none', 'LineWidth',2);
    hold on
    scatter(num_layers_v(p), p_tanh_mean, 200, 'd', 'filled', ...
    'MarkerFaceAlpha', 0.4, ...      
    'MarkerFaceColor', green_rgb);
    
    
    errorbar(num_layers_v(p), p_mean, p_err(1), p_err(2),'s','color',red_rgb,'MarkerSize', 15,'CapSize',....
        15,'MarkerFaceColor','none', 'LineWidth',2);
    
    scatter(num_layers_v(p), p_mean, 200, 's', 'filled', ...
    'MarkerFaceAlpha', 0.33, ...     
    'MarkerFaceColor', red_rgb);


    

end



xlabel("p")

ylabel("<E>/n")
legend("tanh-trained-inferred", "", "trained t" + ...
    "anh & inferred on Gompertz")
xticks([1e2 1e3 1e4 1e5]);

xlabel('p');
xscale('log')
xlim([50 1.5e5])
ylabel('Approximation Ratio at n=26');
ax= gca; ax.FontSize=20; ax.FontName='Arial';
ylim([0.95, 1.001])
hold off
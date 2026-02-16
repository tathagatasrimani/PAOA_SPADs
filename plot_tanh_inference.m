clear all
clc
%% ========================================================================
%  PAOA vs QAOA Benchmarking for SK Model
%  ========================================================================
%  
%  Author:   Abdelrahman, Abdelrahman
%  Lab:      OPUS Lab, UCSB
%  Date:     November 13, 2025
%  
%  Purpose:
%    This script benchmarks the performance of PAOA (Probabilistic Approximate Optimization
%    Algorithm) against QAOA (Quantum Approximate Optimization
%    Algorithm) for solving Sherrington-Kirkpatrick (SK) model problems.
%    The script uses two different schedules trained using PAOA:
%    1. Tanh-based schedule
%    2. Gompertz-based schedule (inferred from tanh training)
%  
%  Inputs:
%    - avg_energy_per_spin_avg_schedule_2p_26_trained_tanh_inferred_gompertz.mat
%    - avg_energy_per_spin_avg_schedule_2p_26_test_instances_tanh.mat
%    - ground_energy_n_26.mat
%    - QAOA_results/out_p*.txt (QAOA benchmark results for p = 1 to 17)
%  
%  Outputs:
%    - Approximation ratio plots comparing QAOA vs PAOA (tanh and Gompertz)
%      with 95% confidence intervals
%    - Residual energy plots with 95% confidence intervals
%  
%  System Parameters:
%    - System size: n = 26 spins
%    - Maximum QAOA layers: p = 17
%    - Number of test instances: 30
%    - Confidence level: 95% (alpha = 0.05)
%  
%  Notes:
%    - Ground state energies are pre-calculated using exhaustive enumeration
%    - Bootstrap confidence intervals (10,000 samples) are used for error bars
%  
%  Visualization:
%    - Blue circles: QAOA results
%    - Green diamonds: PAOA with tanh schedule
%    - Red squares: PAOA trained on tanh, inferred on Gompertz
%  
%  ========================================================================

%% Load pre-computed data
load("data/figure_3/avg_energy_per_spin_avg_schedule_2p_26_trained_tanh_inferred_gompertz.mat")
tanh_avg = load("data/figure_3/avg_energy_per_spin_avg_schedule_2p_26_test_instances_tanh.mat");
tanh_avg = tanh_avg.avg_energy_per_spin_avg_schedule_2p_26;
load("data/figure_3/ground_energy_n_26.mat")
ground_energies = E_average_per_spin;

% Parameters
n = 26; % system size

% Initialize container assuming maximum p = 17
max_p = 17;
num_instances = 30;
data_all = NaN(max_p, num_instances);  % Use NaN to avoid uninitialized rows

%% %%%%%%%%%%%%%%%%%%%%%%%%% Residual Energy %%%%%%%%%%%%%%%%%%%%%%%%%

blue_rgb  = [hex2dec('4E') hex2dec('72') hex2dec('B0')] / 255;
red_rgb   = [hex2dec('C4') hex2dec('4E') hex2dec('52')] / 255;
green_rgb = [hex2dec('55') hex2dec('A8') hex2dec('68')] / 255;
purple_rgb = [hex2dec('81') hex2dec('72') hex2dec('B2')] / 255;


p_means = nan(1, max_p);
p_tanh_means = nan(1, max_p);

figure(1)
for p = 1:max_p
    
    
    yvals = data_all(p, :) / n;
    
    % residual energies
    PAOA_AR_gompertz = avg_energy_per_spin_avg_schedule_2p_26{p}'-ground_energies;
    PAOA_AR_tanh = tanh_avg{p}'-ground_energies;
    alpha  = 0.05;                         % 95 % CI
    % ----------  95 % CIs with bootci ----------
    [pCI_lo, pCI_hi] = bootci(1e4,{@mean, PAOA_AR_gompertz}, 'alpha', alpha, 'type','per');
    [ptanhCI_lo, ptanhCI_hi] = bootci(1e4,{@mean, PAOA_AR_tanh}, 'alpha', alpha, 'type','per');
    % Point estimates (sample means)
    p_mean = mean(PAOA_AR_gompertz);
    p_tanh_mean = mean(PAOA_AR_tanh);
    
    % vectors
    p_means(p) = p_mean;
    p_tanh_means(p) = p_tanh_mean;
    
    % Convert CI limits to symmetric error-bar lengths
    p_err = [p_mean - pCI_lo; pCI_hi - p_mean];
    p_tanh_err = [p_tanh_mean - ptanhCI_lo; ptanhCI_hi - p_tanh_mean];
    
    
    errorbar(p, p_tanh_mean, p_tanh_err(1), p_tanh_err(2),'d','color',green_rgb,'MarkerSize', 15,'CapSize',...
        15, 'MarkerFaceColor', 'none', 'LineWidth',2);

    hold on;

    scatter(p, p_tanh_mean, 200, 'd', 'filled', ...
    'MarkerFaceAlpha', 0.4, ...      % 33% opacity
    'MarkerFaceColor', green_rgb);
   
    errorbar(p, p_mean, p_err(1), p_err(2),'s','color',red_rgb,'MarkerSize', 15,'CapSize',....
        15,'MarkerFaceColor','none', 'LineWidth',2);
    
    scatter(p, p_mean, 200, 's', 'filled', ...
    'MarkerFaceAlpha', 0.33, ...      % 33% opacity
    'MarkerFaceColor', red_rgb);


   
end

xlabel("p")
ylabel("<E>/n")
legend("PAOA (tanh-tanh)", "", "PAOA (tanh-Gompertz)")
xticks([1 3 5 7 9 11 13 15 17]);
xlabel('p');
ylabel('Residual energy at n=26');
ax= gca; ax.FontSize=20; ax.FontName='Arial';
xscale('log')
yscale('log')
xlim([0.8, 20])
ylim([1e-2, 0.5])


%% ************************************************ Approximation ratio *****************************************

blue_rgb  = [hex2dec('4E') hex2dec('72') hex2dec('B0')] / 255;
red_rgb   = [hex2dec('C4') hex2dec('4E') hex2dec('52')] / 255;
green_rgb = [hex2dec('55') hex2dec('A8') hex2dec('68')] / 255;
purple_rgb = [hex2dec('81') hex2dec('72') hex2dec('B2')] / 255;


figure(2)

for p = 1:max_p
    
    
    yvals = data_all(p, :) / n;

    PAOA_AR_gompertz = avg_energy_per_spin_avg_schedule_2p_26{p}'./ground_energies;
    PAOA_AR_tanh = tanh_avg{p}'./ground_energies;
    alpha  = 0.05;                         % 95 % CI
    % ----------  95 % CIs with bootci ----------
    [pCI_lo, pCI_hi] = bootci(1e4,{@mean, PAOA_AR_gompertz}, 'alpha', alpha, 'type','per');
    [ptanhCI_lo, ptanhCI_hi] = bootci(1e4,{@mean, PAOA_AR_tanh}, 'alpha', alpha, 'type','per');
    % Point estimates (sample means)
    p_mean = mean(PAOA_AR_gompertz);
    p_tanh_mean = mean(PAOA_AR_tanh);
    % Convert CI limits to symmetric error-bar lengths
    p_err = [p_mean - pCI_lo; pCI_hi - p_mean];
    p_tanh_err = [p_tanh_mean - ptanhCI_lo; ptanhCI_hi - p_tanh_mean];



    errorbar(p, p_tanh_mean, p_tanh_err(1), p_tanh_err(2),'d','color',green_rgb,'MarkerSize', 15,'CapSize',...
        15, 'MarkerFaceColor', 'none', 'LineWidth',2);

    hold on;

    scatter(p, p_tanh_mean, 200, 'd', 'filled', ...
    'MarkerFaceAlpha', 0.4, ...      % 33% opacity
    'MarkerFaceColor', green_rgb);
    
    errorbar(p, p_mean, p_err(1), p_err(2),'s','color',red_rgb,'MarkerSize', 15,'CapSize',....
        15,'MarkerFaceColor','none', 'LineWidth',2);
    
    scatter(p, p_mean, 200, 's', 'filled', ...
    'MarkerFaceAlpha', 0.33, ...      % 33% opacity
    'MarkerFaceColor', red_rgb);

end


xlabel("p")
ylabel("<E>/n")
legend("PAOA (tanh-tanh)", "", "PAOA (tanh-Gompertz)")
xticks([1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17]);
xlim([0, 17.5])
xlabel('p');
ylabel('Approximation Ratio at n=26');
ax= gca; ax.FontSize=20; ax.FontName='Arial';
ylim([0.4, 1])
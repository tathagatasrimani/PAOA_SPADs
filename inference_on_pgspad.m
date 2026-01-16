clc; clear all; warning('off', 'all');

test_instances_list = 1:30;
for test_instance_idx = 1:length(test_instances_list)
    % load setup
    Xstart = 15; % beginning ROW for the scanning within int[0,31]
    Xend   = 15; % ending ROW for the scanning within int[0,31] & > Xstart
    Ystart = 31; % beginning COL for the scanning within int[0,63]
    Yend = 31;   % ending COL for the scanning within int[0,63] & > Ystart
    
    % scan time-frequency:
    activation_vec       =  0.002; %0.002; % 0005    % activation time (in seconds)
    Freq            =       10e5;       % Sampling frequency of NIDAq
    
    %CLR will be sent to confirm that counting started in the first place
    % control signal pattern
    sample_SEL_org      =       [10 80 10]; % in percent
    sample_CTRL_org     =       [10 80 10]; % in percent
    sample_DEC1_org     =       [10 80 10]; % in percent
    sample_DEC2_org     =       [10 80 10]; % in percent
    sample_CLR_org      =       [10 30 10 50]; % in percent
    sample_VPRE_org     =       [10 80 10]; % in percent
    
    VA = 12; % anode voltage, <=13; polarity is reversed in the hardware
    VDD = 3.3; % chip operates at 3.3 V
    VR = 3.3; % do not change
    VQ = 2.5; % do not change
    VBODY = 3.3; % do not change
    
    [X,Y] = meshgrid(round(Xstart):round(Xend),round(Ystart):round(Yend));
    spad_coordinate_mat = [X(:),Y(:)]; % Making INTEGER in case decimal is given
    
    DinDataWidth = 	round((activation_vec*Freq)/(sample_VPRE_org(2)))*100; % Input data length
    SAMPLES_TO_READ = DinDataWidth;         % length of sampled data vector
    ChannelNumber = 16;                     % Needed for this experiment
    DinChannel = zeros(ChannelNumber,DinDataWidth); 
    
    scaling_sample = round(DinDataWidth/100);
    sample_SEL = sample_SEL_org*scaling_sample;    
    sample_CTRL = sample_CTRL_org*scaling_sample;   
    sample_DEC1 = sample_DEC1_org*scaling_sample;   
    sample_DEC2 = sample_DEC2_org*scaling_sample;   
    sample_CLR = sample_CLR_org*scaling_sample;   
    sample_VPRE = sample_VPRE_org*scaling_sample;   
    
    % waveform for CLR (ONCE)
    wav_CLR = [ones(1,sample_CLR(1)), zeros(1,sample_CLR(2)), zeros(1,sample_CLR(3)), zeros(1,sample_CLR(4))];
    % waveform for PRE (ONCE)
    wav_VPRE = [zeros(1,sample_VPRE(1)), ones(1,sample_VPRE(2)), zeros(1,sample_VPRE(3))];
    
    EXT_CLK = zeros(1,DinDataWidth);
    LP =  zeros(1,DinDataWidth);
    spad_idx = 1;
    AddY_bin = de2bi(spad_coordinate_mat(spad_idx,2),6)';
    % waveform for SEL with first 5 bits of AddY_bin starting from LSB
    wav_CTRL = [zeros(5,sample_CTRL(1)), repmat(AddY_bin(1:5),[1,sample_CTRL(2)]), zeros(5,sample_CTRL(3))];
    % waveform for DEC1 with the sixth bit (MSB)
    wav_DEC1 = [zeros(1,sample_DEC1(1)), repmat(~AddY_bin(6),[1,sample_DEC1(2)]), zeros(1,sample_DEC1(3))];
    % waveform for DEC2 with the complement of DEC1
    wav_DEC2 = [zeros(1,sample_DEC2(1)), repmat(AddY_bin(6),[1,sample_DEC2(2)]), zeros(1,sample_DEC2(3))];
    % five bit binary conversion of the X address
    AddX_bin = de2bi(spad_coordinate_mat(spad_idx,1),5)';
    % waveform for CTRL with 5 bits of AddX_bin starting from LSB
    wav_SEL = [zeros(5,sample_SEL(1)), repmat(AddX_bin,[1,sample_SEL(2)]), zeros(5,sample_SEL(3))];
    % clearing variable
    clear AddY_bin AddX_bin;
    
    DinChannel(1:16,:) = [wav_CTRL;wav_CLR;wav_SEL;EXT_CLK;LP;wav_DEC1;wav_DEC2;wav_VPRE];
    Din = bi2de(DinChannel')';
    
    keithley_2230G_tripSupl(1, [VR, 20e-3], [VQ, 20e-3], [VBODY, 30e-3])
    pause(1)
    
    test_instance = test_instances_list(test_instance_idx);
    load(['data/test_instances/test_', num2str(test_instance), '.mat']);
    load('data/selected_devices.mat');
    load('data/avg_schedule.mat');
    J = J*sqrt(length(J));
    
    spad_count = length(spads_idx);
    num_of_iteration = 50;
    
    state_vector_top = ones(26, 1);
    state_matrix = ones(num_of_iteration, 26);
    
    flip_flag_top = 1;
    E = zeros(length(avg_schedule), num_of_iteration);
    
    old_vg = VQ;
    
    for i = 1:num_of_iteration
        if rem(i,10) == 1
            disp(".. Sweeping for voltage bias ..")
            h = sweep_for_h(spad_count, VA, VDD, activation_vec, spads_idx, SAMPLES_TO_READ, Freq, wav_VPRE, wav_CLR);
            h = h(1:26);
        end
        for schedule_idx = 1:length(avg_schedule)
            state_vector_top = ones(26, 1);
            beta = avg_schedule{schedule_idx};
            tic
            for step = 1:size(beta, 1)
                for id = 1:length(h)
                    if id< length(J)/2
                        beta_value = beta(step, 1);
                    else
                        beta_value = beta(step, 2);
                    end
        
                    [id_y, id_x] = get_spad_ind(spads_idx(id));
                    
                    [vg, ~] = calc_vg_in(state_vector_top(:, 1), beta_value * J / 20, h, id);
                    keithley_2230G_tripSupl(7, [VA, 50e-3], [vg, 1e-3], [VDD, 200e-3]);
                    disp(['Experiment: ' num2str(i)])
                    disp(E(:, i));
                    delay_ratio = ceil(abs(vg - old_vg));
                    pause(delay_ratio * 0.1 + 0.1);
                    old_vg = vg;
                    Din = switch_spad(id_x, id_y, activation_vec);
                    [state_vector_top(id, 1), ~] = get_sample(Din,SAMPLES_TO_READ,Freq,wav_VPRE,wav_CLR,flip_flag_top,1);
                end
            end
            state_matrix(i, :) = state_vector_top;
            toc
        
            state_vector_top = state_vector_top * 2 - 1;
            E(schedule_idx, i) =-0.5*state_vector_top'*J*state_vector_top/sqrt(length(state_vector_top));
            E(schedule_idx, i)= E(schedule_idx, i)./length(J);
            save(['data/device_measurements/SK_', num2str(num_of_iteration),'_exps_test_instance_', num2str(test_instance),'.mat'], 'E');
        end
    end
    all_OFF
end

function [binary_data_top, binary_data_bot] = get_sample(Din,SAMPLES_TO_READ,Freq,wav_VPRE,wav_CLR,flip_flag_top, flip_flag_bot)
    for idx = 1:1
        Dout=Dev1_Gen_acq_MATLAB_IO_demo_v1_msajal(Din,SAMPLES_TO_READ,Freq);
        
        Dout_Bin = de2bi(Dout,16);
        TOPDout = bi2de(Dout_Bin(:,1:8));
        BOTDout = bi2de(Dout_Bin(:,9:16));
        
        
        % activation duration isolation
        actv_end = find(diff(wav_VPRE)==-1);
        
        CLRdown = find(diff(wav_CLR)==-1);
        
        TOP_DC_temp = diff(TOPDout(CLRdown(1):actv_end));
        TOP_DC_temp(find(TOP_DC_temp<0)) = 0;
        BOT_DC_temp = diff(BOTDout(CLRdown(1):actv_end));
        BOT_DC_temp(find(BOT_DC_temp<0)) = 0;
        
        DCRStore_mean(idx) = sign(sum(TOP_DC_temp));
        DCRStore_mean2(idx) = sign(sum(BOT_DC_temp));
    end
    if flip_flag_top
        binary_data_top = (1-(DCRStore_mean));
    else
        binary_data_top = ((DCRStore_mean));    
    end
    
    if flip_flag_bot
        binary_data_bot = (1-(DCRStore_mean2));
    else
        binary_data_bot = ((DCRStore_mean2));    
    end

end

function [vg, out_sign] = calc_vg_in(Vo, J, h, idx)
    Vo = Vo * 2 - 1;

    I = 0;
    for jj = 1:length(h)
        I = I + J(idx, jj) .* Vo(jj, 1);
    end
    
    vg = I + h(idx);
    out_sign = 1;

    if vg >= 4
        vg = 4;
    elseif vg < 1
        vg = 1;
    end
end

function Din = switch_spad(idx, idy, activation_vec)
    Freq            =       10e5;       % Sampling frequency of NIDAq

    %CLR will be sent to confirm that counting started in the first place
    % control signal pattern
    sample_SEL_org      =       [10 80 10]; % in percent
    sample_CTRL_org     =       [10 80 10]; % in percent
    sample_DEC1_org     =       [10 80 10]; % in percent
    sample_DEC2_org     =       [10 80 10]; % in percent
    sample_CLR_org      =       [10 30 10 50]; % in percent
    sample_VPRE_org     =       [10 80 10]; % in percent


    DinDataWidth = 	round((activation_vec*Freq)/(sample_VPRE_org(2)))*100; % Input data length
    ChannelNumber = 16;                     % Needed for this experiment
    DinChannel = zeros(ChannelNumber,DinDataWidth); 

    scaling_sample = round(DinDataWidth/100);
    sample_SEL = sample_SEL_org*scaling_sample;    
    sample_CTRL = sample_CTRL_org*scaling_sample;   
    sample_DEC1 = sample_DEC1_org*scaling_sample;   
    sample_DEC2 = sample_DEC2_org*scaling_sample;   
    sample_CLR = sample_CLR_org*scaling_sample;   
    sample_VPRE = sample_VPRE_org*scaling_sample;   

    % waveform for CLR (ONCE)
    wav_CLR = [ones(1,sample_CLR(1)), zeros(1,sample_CLR(2)), zeros(1,sample_CLR(3)), zeros(1,sample_CLR(4))];
    % waveform for PRE (ONCE)
    wav_VPRE = [zeros(1,sample_VPRE(1)), ones(1,sample_VPRE(2)), zeros(1,sample_VPRE(3))];

    EXT_CLK = zeros(1,DinDataWidth);
    LP =  zeros(1,DinDataWidth);


    AddY_bin = de2bi(idy,6)';
    AddX_bin = de2bi(idx,5)';
    
    wav_CTRL = [zeros(5,sample_CTRL(1)), repmat(AddY_bin(1:5),[1,sample_CTRL(2)]), zeros(5,sample_CTRL(3))];
    % waveform for DEC1 with the sixth bit (MSB)
    wav_DEC1 = [zeros(1,sample_DEC1(1)), repmat(~AddY_bin(6),[1,sample_DEC1(2)]), zeros(1,sample_DEC1(3))];
    % waveform for DEC2 with the complement of DEC1
    wav_DEC2 = [zeros(1,sample_DEC2(1)), repmat(AddY_bin(6),[1,sample_DEC2(2)]), zeros(1,sample_DEC2(3))];
    wav_SEL = [zeros(5,sample_SEL(1)), repmat(AddX_bin,[1,sample_SEL(2)]), zeros(5,sample_SEL(3))];
    % clearing variable
%     clear AddY_bin AddX_bin;

    DinChannel(1:16,:) = [wav_CTRL;wav_CLR;wav_SEL;EXT_CLK;LP;wav_DEC1;wav_DEC2;wav_VPRE];
    Din = bi2de(DinChannel')';
end


function h = sweep_for_h(spad_count, VA, VDD, activation_vec, spads_idx, SAMPLES_TO_READ, Freq, wav_VPRE, wav_CLR)
    % tic
    num_of_iteration = 20;
    vg = 1.8:0.01:2.3;
    % vg = 1.8:0.1:1.81;

    prob_50_diff = ones(spad_count, 1);

    h = zeros(spad_count, 1);
    
    for id_vg = 1:length(vg)
        state_vector_top = zeros(spad_count, 1);
        state_matrix_top = zeros(num_of_iteration,spad_count);
        prob_of_one_top = zeros(spad_count, 1);
        keithley_2230G_tripSupl(7, [VA, 50e-3], [vg(id_vg), 1e-3], [VDD, 200e-3]);
        pause(0.1);
        for i = 1:num_of_iteration
            for id_spad = 1:spad_count
                [id_y, id_x] = get_spad_ind(spads_idx(id_spad));
        
                Din = switch_spad(id_x, id_y, activation_vec);
                [state_vector_top(id_spad, 1), ~] = get_sample(Din,SAMPLES_TO_READ,Freq,wav_VPRE,wav_CLR,1, 1);
        
            end
            state_matrix_top(i,:) = state_vector_top;
            prob_of_one_top = sum(state_matrix_top, 1) / i;
        end

        for id_spad = 1:spad_count
            if abs(prob_of_one_top(id_spad) - 0.5) < prob_50_diff(id_spad)
                prob_50_diff(id_spad) = abs(prob_of_one_top(id_spad) - 0.5);
                h(id_spad,1) = vg(id_vg);
            end
        end
    end
end
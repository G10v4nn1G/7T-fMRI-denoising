%
% This script reads physiological signals (cardiac and respiratory) recorded
% in parallel by two systems during 7T fMRI acquisition:
%
%   - BIOPAC: records at ~1 kHz using a pulse oximeter (cardiac) and a
%     respiratory pad. Recording is started manually and includes the fMRI
%     volume trigger as a fourth channel.
%   - Siemens scanner: records at ~50 Hz using a pulse oximeter (cardiac)
%     and a respiratory bellow. Recording is triggered automatically by the
%     scanner.
%
% Input (per fMRI session):
%   - <label>.mat  : BIOPAC data (4 columns at ~1 kHz):
%       col 1: respiratory trace
%       col 2: cardiac (pulse) trace
%       col 3: BPM (heart rate)
%       col 4: fMRI volume triggers
%   - <label>.puls : Siemens cardiac trace (~50 Hz, Siemens VB17 format)
%   - <label>.resp : Siemens respiratory trace (~50 Hz, Siemens VB17 format)
%
% The script temporally aligns Siemens traces to the BIOPAC fMRI volume trigger
% using cross-correlation (xcorr). This is necessary because the BIOPAC recording
% is started manually and is not synchronised a priori with the scanner clock.
%
% The BIOPAC sampling rate is estimated from the fMRI volume triggers (column 4),
% using the known TR. The Siemens sampling rate is set to 1/20 of the BIOPAC rate
% (verified with moving-window correlation; see movcorr plots).
%
% Usage:
%   Run once with the SAVE section commented out to inspect signal quality plots
%   and select the best cardiac/respiratory source per subject.
%   Then uncomment the SAVE section and re-run to write the output .mat file.
%
% Output:
%   <label>__RETROICOR.mat  containing the variable
%   "trgSlc_trgVol_CARDIO_RESP_50Hz_TR994ms" (matrix, N x 4, at ~50 Hz):
%       col 1: synthetic slice trigger (3D-EPI has no slice timing; required by RETROICOR)
%       col 2: fMRI volume trigger (from BIOPAC)
%       col 3: cardiac trace (best source: BIOPAC or Siemens, chosen per subject)
%       col 4: respiratory trace (best source: BIOPAC or Siemens, chosen per subject)
%
% Dataset notes:
%   TR = 994 ms, 533 volumes per session (after trimming).
%   In general, BIOPAC cardiac quality is better (less noise, no clipping);
%   Siemens respiratory quality is generally better (bellow vs. pad).
%   One subject had only Siemens traces (no BIOPAC .mat file available).
%   For one subject the BIOPAC respiratory trace was not inverted (see note below).
%
% Acquisition-specific alignment parameters (estimated from a reference subject
% with excellent signal quality in both systems, confirmed across other subjects):
%   best_CARDIO_shift_points = 183  (3.66 s at 50 Hz)
%   best_RESP_shift_points   = 154  (3.08 s at 50 Hz)
% These represent the fixed delay between Siemens recording start
% (triggered by dummy scans) and the first fMRI volume trigger in BIOPAC.
%
% Required external function: movcorr.m (moving-window correlation; not native MATLAB)
%
% giovanni.giulietti@gmail.com [Aug 2022]
%

clear all
close all

% =========================================================================
% PARAMETERS
% =========================================================================
TR_ms = 994;               % Repetition time in ms

% Maximum cross-correlation lag (in samples at ~50 Hz):
%   500 samples = +/- 10 s (cardiac)
%   3000 samples = +/- 60 s (respiratory)
shift_xcorr_cardio = 500;
shift_xcorr_resp   = 3000;

% Moving-window size for local correlation verification (movcorr):
movcorr_window_cardio = 50;   % cardiac (shorter period)
movcorr_window_resp   = 600;  % respiratory (longer period)

% Fixed alignment shift estimated from reference subject (confirmed across all subjects):
best_CARDIO_shift_points = 183; % samples at ~50 Hz (= 3.66 s)
best_RESP_shift_points   = 154; % samples at ~50 Hz (= 3.08 s)

% Number of fMRI volumes to retain for RETROICOR covariates
num_vols_fMRI_x_covariates = 533;

% Add directory containing movcorr.m to path
addpath('/path/to/scripts');

% =========================================================================
% INPUT FILE SELECTION
% =========================================================================
cd('/path/to/physio/data')
[mat_file,  path_mat]  = uigetfile('*.mat',  'Select BIOPAC .mat file');
[puls_file, path_puls] = uigetfile('*.puls', 'Select Siemens .puls file', path_mat);
[resp_file, path_resp] = uigetfile('*.resp', 'Select Siemens .resp file', path_mat);

% =========================================================================
% LOAD BIOPAC DATA
% =========================================================================
% Variable "data" (4 columns at ~1 kHz):
%   col 1: respiratory trace
%   col 2: cardiac (pulse) trace
%   col 3: BPM
%   col 4: fMRI volume triggers (value = 5 when trigger ON)
load(strcat(path_mat, mat_file))

cardio_biopac  = data(:, 2);
resp_biopac    = data(:, 1);
trigger_biopac = data(:, 4);
triggerX       = find(trigger_biopac == 5);

% =========================================================================
% ESTIMATE BIOPAC SAMPLING RATE FROM fMRI TRIGGERS
% =========================================================================
% Each fMRI trigger consists of 10 consecutive samples equal to 5.
[num_triggerX, ~] = size(triggerX);
num_triggerX = num_triggerX / 10;

TR_sec = TR_ms / 1000;
num_punti_camp_biopac_in_1_TR = round((triggerX(end-9) - triggerX(1)) / (num_triggerX - 1));
freq_camp_biopac_Hz  = num_punti_camp_biopac_in_1_TR / TR_sec;  % ~1000 Hz
freq_camp_siemens_Hz = freq_camp_biopac_Hz / 20;                 % ~50 Hz (ratio verified with movcorr)

% =========================================================================
% LOAD SIEMENS CARDIAC (.puls)
% =========================================================================
cd(path_puls);
fileID = fopen(fullfile(path_puls, puls_file));
XXcardio = fread(fileID);
fclose(fileID);
str_YYcardio = char(XXcardio)';
start_PULS_data = strfind(str_YYcardio, '1 2 40 280'); % Siemens VB17 header marker
stop_PULS_data  = strfind(str_YYcardio, '5003');        % Siemens end-of-data marker

cardio_siemens_trigger = str2num(str_YYcardio(start_PULS_data+11 : stop_PULS_data-2));
cardio_siemens = cardio_siemens_trigger(cardio_siemens_trigger < 5000); % exclude cardiac trigger peaks (5000)

% =========================================================================
% LOAD SIEMENS RESPIRATORY (.resp)
% =========================================================================
cd(path_resp);
fileID = fopen(fullfile(path_resp, resp_file));
XXresp = fread(fileID);
fclose(fileID);
str_YYresp = char(XXresp)';
start_RESP_data = strfind(str_YYresp, '1 2 20 2'); % Siemens VB17 header marker
stop_RESP_data  = strfind(str_YYresp, '5003');

resp_siemens_trigger = str2num(str_YYresp(start_RESP_data+9 : stop_RESP_data-2));
resp_siemens = resp_siemens_trigger(resp_siemens_trigger < 5000);

% =========================================================================
% VISUAL CHECK OF RAW SIGNAL QUALITY
% =========================================================================
figure, plot(cardio_siemens);       title('Cardiac - Siemens')
figure, plot(resp_siemens);         title('Respiratory - Siemens')
figure, plot(cardio_biopac);        title('Cardiac - BIOPAC')
figure, plot(resp_biopac);          title('Respiratory - BIOPAC')

% =========================================================================
% RESAMPLE BIOPAC CARDIAC FROM ~1 kHz TO ~50 Hz
% =========================================================================
% Extra 1-second padding is added before and after the fMRI window before
% resampling to avoid edge artefacts, then removed after resampling.
cardio_biopac_fMRI = cardio_biopac( ...
    triggerX(1)   - round(freq_camp_biopac_Hz) : ...
    triggerX(end-9) + round(TR_sec * freq_camp_biopac_Hz) + round(freq_camp_biopac_Hz));

cardio_biopac_fMRI_ds_temp = resample(cardio_biopac_fMRI, 1, 20);
cardio_biopac_fMRI_ds = cardio_biopac_fMRI_ds_temp( ...
    round(freq_camp_siemens_Hz)+1 : end - round(freq_camp_siemens_Hz));

% =========================================================================
% CROSS-CORRELATION: ALIGN SIEMENS CARDIAC TO BIOPAC
% =========================================================================
XC1cardio = xcorr(cardio_siemens, cardio_biopac_fMRI_ds, shift_xcorr_cardio);
figure, plot(XC1cardio); title('Cross-correlation: Siemens vs BIOPAC cardiac')

t_max_XC1cardio = find(XC1cardio == max(XC1cardio));
t_max_XC1cardio = t_max_XC1cardio(1);
delta_t_siemens_sec_cardio = (t_max_XC1cardio - shift_xcorr_cardio) / freq_camp_siemens_Hz

% Rescale for overlay plotting
mean_cardio_biopac  = mean(cardio_biopac_fMRI_ds);
std_cardio_biopac   = std(cardio_biopac_fMRI_ds);
mean_cardio_siemens = mean(cardio_siemens);
std_cardio_siemens  = std(cardio_siemens);
cardio_siemens_zero          = cardio_siemens         - mean_cardio_siemens;
cardio_biopac_fMRI_ds_zero   = cardio_biopac_fMRI_ds  - mean_cardio_biopac;

cardio_siemens_zero_fMRI = cardio_siemens_zero(abs(t_max_XC1cardio - shift_xcorr_cardio) : end)';
cardio_biopac_fMRI_ds_zero_rescaled = cardio_biopac_fMRI_ds_zero * std_cardio_siemens / std_cardio_biopac;

figure
plot(cardio_siemens_zero_fMRI); hold on
plot(cardio_biopac_fMRI_ds_zero_rescaled, 'r')
title('Cardiac: Siemens [blue] vs BIOPAC [red], time-aligned to 1st fMRI volume, rescaled')

% Moving-window correlation to verify that sampling rate ratio = 20
figure
plot(movcorr(cardio_siemens_zero_fMRI(1:25000), ...
             cardio_biopac_fMRI_ds_zero_rescaled(1:25000), movcorr_window_cardio))
ylim([-1 1])
title('Moving-window correlation: Siemens vs BIOPAC cardiac (should be ~1 throughout)')

% =========================================================================
% RESAMPLE BIOPAC RESPIRATORY FROM ~1 kHz TO ~50 Hz
% =========================================================================
% NOTE: the BIOPAC respiratory trace is typically inverted (inspiration = low signal)
% due to sensor mounting conventions. The inversion below corrects for this.
% If the trace is NOT inverted for a particular subject, comment out the
% inversion block and use resp_biopac_pos directly.
min_resp_biopac  = min(resp_biopac);
resp_biopac_pos  = resp_biopac + min_resp_biopac;
max_resp_biopac_pos = max(resp_biopac_pos);
resp_biopac_inv  = max_resp_biopac_pos - resp_biopac_pos; % inversion (use for most subjects)
% resp_biopac_inv = resp_biopac_pos;                       % no inversion (uncomment if needed)

resp_biopac_fMRI = resp_biopac_inv( ...
    triggerX(1)   - round(freq_camp_biopac_Hz) : ...
    triggerX(end-9) + round(TR_sec * freq_camp_biopac_Hz) + round(freq_camp_biopac_Hz));

resp_biopac_fMRI_ds_temp = resample(resp_biopac_fMRI, 1, 20);
resp_biopac_fMRI_ds = resp_biopac_fMRI_ds_temp( ...
    round(freq_camp_siemens_Hz)+1 : end - round(freq_camp_siemens_Hz));

% =========================================================================
% CROSS-CORRELATION: ALIGN SIEMENS RESPIRATORY TO BIOPAC
% =========================================================================
mean_resp_biopac  = mean(resp_biopac_fMRI_ds);
std_resp_biopac   = std(resp_biopac_fMRI_ds);
mean_resp_siemens = mean(resp_siemens);
std_resp_siemens  = std(resp_siemens);
resp_siemens_zero        = resp_siemens        - mean_resp_siemens;
resp_biopac_fMRI_ds_zero = resp_biopac_fMRI_ds - mean_resp_biopac;

XC1resp = xcorr(resp_siemens, resp_biopac_fMRI_ds, shift_xcorr_resp);
figure, plot(XC1resp); title('Cross-correlation: Siemens vs BIOPAC respiratory')

t_max_XC1resp = find(XC1resp == max(XC1resp));
t_max_XC1resp = t_max_XC1resp(1);
delta_t_siemens_sec_resp = (t_max_XC1resp - shift_xcorr_resp) / freq_camp_siemens_Hz

resp_siemens_zero_fMRI = resp_siemens_zero(abs(t_max_XC1resp - shift_xcorr_resp) : end)';
resp_biopac_fMRI_ds_zero_rescaled = resp_biopac_fMRI_ds_zero * std_resp_siemens / std_resp_biopac;

figure
plot(resp_siemens_zero_fMRI); hold on
plot(resp_biopac_fMRI_ds_zero_rescaled, 'r')
title('Respiratory: Siemens [blue] vs BIOPAC [red], time-aligned to 1st fMRI volume, rescaled')

min_length_resp_50Hz = min(length(resp_biopac_fMRI_ds_zero), length(resp_siemens_zero_fMRI));
figure
plot(movcorr(resp_siemens_zero_fMRI(1:min_length_resp_50Hz), ...
             resp_biopac_fMRI_ds_zero(1:min_length_resp_50Hz), movcorr_window_resp))
ylim([-1 1])
title('Moving-window correlation: Siemens vs BIOPAC respiratory (should be ~1 throughout)')

% =========================================================================
% APPLY BEST ALIGNMENT PARAMETERS (fixed shifts estimated from reference subject)
% =========================================================================
% These shifts align Siemens traces to the fMRI volume trigger (BIOPAC).
% The Siemens recording starts at the first dummy scan (not saved); these
% parameters represent the fixed delay to the first acquired fMRI volume.
resp_siemens_zero_fMRI_BESTparam   = resp_siemens_zero(best_RESP_shift_points+1   : end)';
cardio_siemens_zero_fMRI_BESTparam = cardio_siemens_zero(best_CARDIO_shift_points+1 : end)';

% Overlay plot with best-parameter alignment:
t_vec_resp   = (1/freq_camp_siemens_Hz : 1/freq_camp_siemens_Hz : length(resp_siemens_zero_fMRI_BESTparam)/freq_camp_siemens_Hz);
t_vec_cardio = (1/freq_camp_siemens_Hz : 1/freq_camp_siemens_Hz : length(cardio_siemens_zero_fMRI_BESTparam)/freq_camp_siemens_Hz);
t_vec_biopac_resp   = (1/freq_camp_siemens_Hz : 1/freq_camp_siemens_Hz : length(resp_biopac_fMRI_ds_zero_rescaled)/freq_camp_siemens_Hz);
t_vec_biopac_cardio = (1/freq_camp_siemens_Hz : 1/freq_camp_siemens_Hz : length(cardio_biopac_fMRI_ds_zero_rescaled)/freq_camp_siemens_Hz);

figure
plot(t_vec_resp,   resp_siemens_zero_fMRI_BESTparam);   hold on
plot(t_vec_biopac_resp,   resp_biopac_fMRI_ds_zero_rescaled,   'k')
plot(t_vec_cardio, cardio_siemens_zero_fMRI_BESTparam,  'r')
plot(t_vec_biopac_cardio, cardio_biopac_fMRI_ds_zero_rescaled, 'g')
title(sprintf('Best-parameter alignment: cardiac [Siemens:red / BIOPAC:green]; resp [Siemens:blue / BIOPAC:black] | TR=%d ms', TR_ms))
xlabel('Time (s)'); ylabel('a.u.')

% =========================================================================
% COMPUTE fMRI VOLUME TRIGGER (from BIOPAC, resampled to ~50 Hz)
% =========================================================================
trigger_biopac_fMRI = trigger_biopac( ...
    triggerX(1) : triggerX(end-9) + round(TR_ms * freq_camp_biopac_Hz / 1000));

trigger_biopac_fMRI_diff = diff(trigger_biopac_fMRI);
x_trigger_neg = find(trigger_biopac_fMRI_diff == min(trigger_biopac_fMRI_diff));
trigger_biopac_fMRI_diff_pos = trigger_biopac_fMRI_diff;
trigger_biopac_fMRI_diff_pos(x_trigger_neg) = 0; % keep only rising edge

trigger_biopac_fMRI_diff_pos_ds = resample(trigger_biopac_fMRI_diff_pos, 1, 20);

[~, x_peak] = findpeaks(trigger_biopac_fMRI_diff_pos_ds, 'MinPeakHeight', 0.1);

DD = length(trigger_biopac_fMRI_diff_pos_ds);
trigger_biopac_fMRI_diff_pos_ds_OK = zeros(1, DD);
trigger_biopac_fMRI_diff_pos_ds_OK(x_peak) = 1;
trigger_biopac_fMRI_diff_pos_ds_OK(1) = 1; % restore first trigger lost by diff

% =========================================================================
% COMPUTE SYNTHETIC SLICE TRIGGER
% =========================================================================
% The 3D-EPI sequence has no slice timing; a synthetic slice trigger is
% created for RETROICOR compatibility (one trigger every ~33 ms within each TR).
VV2 = find(trigger_biopac_fMRI_diff_pos_ds_OK == 1);
LL  = length(trigger_biopac_fMRI_diff_pos_ds_OK);
trigger_excite = zeros(1, LL);
excite = repmat([1 0 0], 1, 16); % 48 elements (~33 ms spacing at 50 Hz)
for k = 1:length(VV2)
    trigger_excite(VV2(k) : VV2(k)+47) = excite;
end

% =========================================================================
% TRIM TO num_vols_fMRI_x_covariates VOLUMES
% =========================================================================
VV = find(trigger_biopac_fMRI_diff_pos_ds_OK == 1);
trigger_biopac_fMRI_diff_pos_ds_OK_x_covariates = ...
    trigger_biopac_fMRI_diff_pos_ds_OK(1 : VV(num_vols_fMRI_x_covariates+1)-1);
LL = length(trigger_biopac_fMRI_diff_pos_ds_OK_x_covariates);

% =========================================================================
% ASSEMBLE RETROICOR COVARIATE MATRIX
% =========================================================================
% Select the best-quality cardiac and respiratory trace per subject.
% In general: BIOPAC cardiac is better; Siemens respiratory is better.
% Uncomment/comment the appropriate lines for each subject.
RETROICOR_cov = zeros(LL, 4);
RETROICOR_cov(:,1) = trigger_excite(1:LL);                                   % slice trigger (synthetic)
RETROICOR_cov(:,2) = trigger_biopac_fMRI_diff_pos_ds_OK_x_covariates;        % volume trigger (BIOPAC)
% RETROICOR_cov(:,3) = cardio_biopac_fMRI_ds_zero_rescaled(1:LL);            % cardiac - BIOPAC
RETROICOR_cov(:,3)  = cardio_siemens_zero_fMRI_BESTparam(1:LL);              % cardiac - Siemens
RETROICOR_cov(:,4)  = resp_siemens_zero_fMRI_BESTparam(1:LL);                % respiratory - Siemens
% RETROICOR_cov(:,4) = resp_biopac_fMRI_ds_zero_rescaled(1:LL);              % respiratory - BIOPAC

% Final quality check plot:
t_vec = (1/freq_camp_siemens_Hz : 1/freq_camp_siemens_Hz : LL/freq_camp_siemens_Hz);
figure
plot(t_vec, RETROICOR_cov(:,1) * 500, 'k'); hold on
plot(t_vec, RETROICOR_cov(:,2) * 500, 'm')
plot(t_vec, RETROICOR_cov(:,3), 'g')
plot(t_vec, RETROICOR_cov(:,4), 'b')
title(sprintf('RETROICOR covariates: slice trigger [black] | volume trigger [magenta] | cardiac [green] | resp [blue] | vols=%d, TR=%d ms', num_vols_fMRI_x_covariates, TR_ms))
xlabel('Time (s)'); ylabel('a.u.')

% =========================================================================
% SAVE OUTPUT (uncomment after visual inspection)
% =========================================================================
trgSlc_trgVol_CARDIO_RESP_50Hz_TR994ms = RETROICOR_cov;
[~, name, ~] = fileparts(mat_file);

cd('/path/to/physio/data/RETROICOR_cov')
save(strcat(name, '__RETROICOR.mat'), 'trgSlc_trgVol_CARDIO_RESP_50Hz_TR994ms')

% To plot saved covariates after loading:
% figure, plot(1/50 : 1/50 : length(trgSlc_trgVol_CARDIO_RESP_50Hz_TR994ms(:,1))/50, ...
%              trgSlc_trgVol_CARDIO_RESP_50Hz_TR994ms)
% Note: triggers = 1, physiological signals ~2000; zoom in to see triggers.

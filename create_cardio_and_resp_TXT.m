%
% This script reads the aligned physiological data produced by
% BIOPAC_SIEMENS_cardio_resp.m and saves cardiac and respiratory traces
% as plain-text files (.txt) for input to the TAPAS-PhysIO toolbox,
% which computes RETROICOR regressors.
%
% Input:
%   Directory containing *__RETROICOR.mat files (one per subject/session).
%   Each .mat file contains the variable "trgSlc_trgVol_CARDIO_RESP_50Hz_TR994ms"
%   (matrix, N x 4):
%       col 1: slice trigger
%       col 2: volume trigger
%       col 3: cardiac trace (50 Hz)
%       col 4: respiratory trace (50 Hz)
%
% Output (per session, saved in the same directory):
%   cardio_<subject>_<session>.txt
%   resp_<subject>_<session>.txt
%
% giovanni.giulietti@gmail.com
%

clear

% Directory containing the *__RETROICOR.mat files
physioDir = '/path/to/physio/data/RETROICOR_cov';
cd(physioDir);

mat_file_list = dir('*__RETROICOR.mat');

for mat_file_num = 1:length(mat_file_list)

    mat_file_name = mat_file_list(mat_file_num).name; % e.g. subj-1_ses-1__RETROICOR.mat
    load(mat_file_name) % loads trgSlc_trgVol_CARDIO_RESP_50Hz_TR994ms

    cardio = trgSlc_trgVol_CARDIO_RESP_50Hz_TR994ms(:, 3);
    resp   = trgSlc_trgVol_CARDIO_RESP_50Hz_TR994ms(:, 4);

    % Use first 12 characters of filename as label (e.g. "subj-1_ses-1")
    label = mat_file_name(1:12);
    save(strcat('cardio_', label, '.txt'), 'cardio', '-ascii')
    save(strcat('resp_',   label, '.txt'), 'resp',   '-ascii')

    clear trgSlc_trgVol_CARDIO_RESP_50Hz_TR994ms cardio resp mat_file_name

end

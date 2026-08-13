%
% This script applies NORDIC thermal denoising to the original fMRI datasets
% (three sessions: epi1, epi2, epi3) as the very first preprocessing step,
% as recommended by Vizioli et al. (2021). After denoising, NIfTI volumes are
% converted from FLOAT to INT16 to save disk space.
%
% NORDIC is applied using magnitude-only mode (phase images not available).
% The g-factor map is also saved for quality inspection.
%
% Required toolbox: NIFTI_NORDIC (freely available at https://github.com/SteenMoeller/NORDIC_Raw)
% Required external tool: AFNI (3dcalc)
%
% Output files per subject (in subject directory):
%   int_N_epi1.nii.gz, int_N_epi2.nii.gz, int_N_epi3.nii.gz  -- thermally denoised fMRI (INT16)
%   gfactor_N_epi?.nii.gz                                       -- g-factor maps
%
% Naming convention used throughout the pipeline:
%   N  = NORDIC thermal denoising
%   r  = motion realignment
%   M  = motion regressors (6 params + 6 first derivatives)
%   R  = RETROICOR physiological regressors (14 total)
%   C5 = aCompCor 5+5 physiological regressors
%
% giovanni.giulietti@gmail.com [Jun 2023]
%

clear

% Add NORDIC toolbox to MATLAB path (adjust path to your local installation)
addpath('/path/to/NORDIC_Raw');

% NORDIC settings
ARG.magnitude_only = 1;   % Use magnitude-only mode (no phase image available)
ARG.save_gfactor_map = 1; % Save g-factor map for quality control

% Root directory containing one subdirectory per subject (e.g., subj-1, subj-2, ...)
dataDir = '/path/to/data/NORDIC_first';
cd(dataDir);

% List subject directories
subj = dir('subj-*');

for k = 1:length(subj)

    cd(subj(k).name);
    fprintf('\n\nApplying NORDIC to 3 fMRI sessions of %s\n\n', subj(k).name)

    % List the three original EPI NIfTI files (first, second, third session)
    epiSess = dir('*.nii.*');

    for j = 1:3

        if contains(epiSess(j).name, 'first')
            fprintf('\n\nApplying NORDIC to epi1 --> N_epi1 ............\n\n')
            NIFTI_NORDIC(epiSess(j).name, epiSess(j).name, 'N_epi1', ARG)
            fprintf('\n\nConverting N_epi1 to INT16 .........\n\n')
            system('3dcalc -a N_epi1.nii -expr a -nscale -datum short -prefix int_N_epi1.nii.gz');
        end

        if contains(epiSess(j).name, 'second')
            fprintf('\n\nApplying NORDIC to epi2 --> N_epi2 ............\n\n')
            NIFTI_NORDIC(epiSess(j).name, epiSess(j).name, 'N_epi2', ARG)
            fprintf('\n\nConverting N_epi2 to INT16 .........\n\n')
            system('3dcalc -a N_epi2.nii -expr a -nscale -datum short -prefix int_N_epi2.nii.gz');
        end

        if contains(epiSess(j).name, 'third')
            fprintf('\n\nApplying NORDIC to epi3 --> N_epi3 ............\n\n')
            NIFTI_NORDIC(epiSess(j).name, epiSess(j).name, 'N_epi3', ARG)
            fprintf('\n\nConverting N_epi3 to INT16 .........\n\n')
            system('3dcalc -a N_epi3.nii -expr a -nscale -datum short -prefix int_N_epi3.nii.gz');
        end

        % Compress g-factor maps
        system('gzip gfactor*.nii');

    end % j (sessions)

    fprintf('\n\nDeleting intermediate FLOAT NIfTI files ...........\n\n')
    delete('N_epi1.nii');
    delete('N_epi2.nii');
    delete('N_epi3.nii');

    cd(dataDir);

end % k (subjects)

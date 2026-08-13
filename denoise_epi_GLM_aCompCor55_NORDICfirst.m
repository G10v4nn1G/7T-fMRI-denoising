%
% GLM denoising of thermally denoised and realigned fMRI (rN_epi) using:
%   - 12 motion regressors (6 realignment parameters + 6 first derivatives)
%   - 10 aCompCor regressors (5 PCA components from CSF ROI + 5 from WM ROI)
%   - 1 constant + 1 linear trend
%   Total: 24 regressors in the design matrix.
%
% This implements the "C5MrN" pipeline:
%   N  = NORDIC thermal denoising (applied first, before realignment)
%   r  = motion realignment (FSL mcflirt)
%   M  = 12 motion regressors
%   C5 = aCompCor 5+5 regressors
%
% aCompCor regressors are extracted orthogonally with respect to the motion
% regressors (using the 'confounds' option of fmri_compcor) to maximise
% independence among regressors in the design matrix.
%
% CSF masks used for aCompCor were manually edited to remove border voxels
% that were poorly coregistered to the fMRI space (see Methods).
% WM masks from CAT12 segmentation were used without editing (threshold 0.99).
%
% The temporal mean is restored to the GLM residual to allow standard
% tSNR computation (mean/std). GLM statistics (beta, p-value, t-statistic)
% are also saved as 4D NIfTI volumes for subsequent spatial analysis.
%
% Required toolboxes:
%   SPM12 + CAT12 (for tissue masks)
%   TAPAS-PhysIO (for realignment parameters; loaded from physio_regressors.mat)
%   fmri_compcor.m (from Mascali et al. 2020 denoising toolbox)
%   GLMfit_GG_function.m (this repository)
%
% Output files per subject/session (e.g. subj-1, session epi1):
%   GLM_meanPlusRes_C5MrN_epi1.nii.gz  -- denoised fMRI
%   GLM_dataFit_C5MrN_epi1.nii.gz      -- noise estimate (GLM fit)
%   GLM_beta_C5MrN_epi1.nii.gz         -- beta maps (one volume per regressor)
%   GLM_p_C5MrN_epi1.nii.gz            -- p-value maps
%   GLM_t_C5MrN_epi1.nii.gz            -- t-statistic maps
%   GLM_regr_x_SPM_C5MrN_epi1.txt      -- design matrix (for SPM 1st-level analysis)
%
% giovanni.giulietti@gmail.com [Jul-Sep 2023]
%

clear
warning off

% =========================================================================
% PATHS (adjust to your local directory structure)
% =========================================================================
dirEPI        = '/path/to/data/NORDIC_first';
dirRegrPhysio = '/path/to/data/NORDIC_first/PARAM_RIALL_plus_RETROICOR';
scriptMascali = '/path/to/scripts/fmri_denoising_Mascali';
scriptGLMfit  = '/path/to/scripts/GLMfit_by_GG';
dirTissueMask = '/path/to/data/tissue_masks';

addpath(genpath(scriptMascali));
addpath(genpath(scriptGLMfit));

cd(dirEPI);

% =========================================================================
% SUBJECT LIST
% =========================================================================
% List subject directories (subj-1, subj-2, ...). Subjects with excessive
% motion in all three fMRI sessions are excluded (see Methods).
subj = [dir('subj-1'); dir('subj-2'); dir('subj-3'); ...
        dir('subj-4'); dir('subj-5'); dir('subj-6'); dir('subj-7')];

num_subj = length(subj);

% =========================================================================
% MAIN LOOP
% =========================================================================
for k = 1:num_subj

    % Check that TAPAS-PhysIO output exists for this subject (session 1)
    name_regr_1 = strcat(subj(k).name, '_1');
    cd(dirRegrPhysio)
    if ~exist(name_regr_1, 'dir')
        continue
    end

    for num_epi = 1:3

        % -----------------------------------------------------------------
        % MOTION REGRESSORS (12: 6 params + 6 first derivatives)
        % -----------------------------------------------------------------
        cd([dirRegrPhysio, '/', subj(k).name, '_', num2str(num_epi)]);
        load('physio_regressors.mat');
        % Columns 15-26 of physio.model.R: 6 realignment params + 6 derivatives
        X_RIALL = physio.model.R(:, 15:26);

        % -----------------------------------------------------------------
        % aCompCor 5+5 REGRESSORS
        % -----------------------------------------------------------------
        cd([dirTissueMask, '/', subj(k).name]);

        % All three fMRI sessions are coregistered to the 265th volume of epi1,
        % so the same tissue masks are used for all sessions.
        ROI1_aCOMPCOR = 'CSF_mask_manually_edited.nii.gz';  % manually edited CSF mask
        ROI2_aCOMPCOR = 'WM_mask_thr099.nii.gz';            % CAT12 WM mask, threshold 0.99
        rois = {ROI1_aCOMPCOR, ROI2_aCOMPCOR};

        dime = [5 5]; % aCompCor 5+5: 5 PCA components from CSF, 5 from WM

        path_rN_epi = strcat(dirEPI, '/', subj(k).name, '/rN_epi', num2str(num_epi), '.nii.gz');

        fprintf('\n\nComputing aCompCor 5+5 regressors for %s session epi%d...\n', ...
                subj(k).name, num_epi);

        % 'confounds' option: aCompCor signals are extracted after orthogonalising
        % the fMRI data with respect to the motion regressors, so that the resulting
        % aCompCor components are maximally independent from motion regressors.
        X_aCOMPCOR_5_5 = fmri_compcor(path_rN_epi, rois, dime, 'confounds', X_RIALL);

        % -----------------------------------------------------------------
        % DESIGN MATRIX: constant + linear trend + 12 RP + 10 aCompCor = 24
        % -----------------------------------------------------------------
        ort_RPs_aCompCor = [X_RIALL  X_aCOMPCOR_5_5];
        [T, ~] = size(ort_RPs_aCompCor);
        ort_cost_trend_RPs_aCompCor = [ones(T,1)  (1:T)'  ort_RPs_aCompCor];
        [~, P] = size(ort_cost_trend_RPs_aCompCor);

        dirEPI_data = strcat(dirEPI, '/', subj(k).name);
        cd(dirEPI_data);

        % Save design matrix for SPM 1st-level analysis (without constant;
        % SPM adds it automatically)
        ort_for_SPM = ort_cost_trend_RPs_aCompCor(:, 2:end);
        save(strcat('GLM_regr_x_SPM_C5MrN_epi', num2str(num_epi), '.txt'), ...
             'ort_for_SPM', '-ascii')

        rN_epi = strcat('rN_epi', num2str(num_epi), '.nii.gz');

        % -----------------------------------------------------------------
        % GLM FIT
        % -----------------------------------------------------------------
        fprintf('\n\nRunning GLM (C5MrN, 24 regressors) on %s of %s...\n\n', ...
                rN_epi, subj(k).name);

        tic
        [res, data_fit, beta_glm, p_beta_glm, t_beta_glm] = ...
            GLMfit_GG_function(rN_epi, ort_cost_trend_RPs_aCompCor, 1);
        toc

        % -----------------------------------------------------------------
        % SAVE DENOISED fMRI AND NOISE ESTIMATE
        % -----------------------------------------------------------------
        name_res = strcat('C5MrN_epi', num2str(num_epi), '.nii');

        fprintf('\n\nSaving denoised fMRI (%s) for %s...\n\n', name_res, subj(k).name);
        niftiwrite(res, name_res);
        niftiwrite(data_fit, strcat('data_fit__', name_res));

        % Copy geometry from original rN_epi
        system(['fslcpgeom ', rN_epi, ' ', name_res]);
        system(['fslcpgeom ', rN_epi, ' ', strcat('data_fit__', name_res)]);

        % Convert to INT16 and gzip to save disk space
        system(['3dcalc -a ', name_res, ' -expr a -nscale -datum short -prefix GLM_meanPlusRes_', name_res]);
        system(['gzip GLM_meanPlusRes_', name_res]);

        system(['3dcalc -a data_fit__', name_res, ' -expr a -nscale -datum short -prefix GLM_dataFit_', name_res]);
        system(['gzip GLM_dataFit_', name_res]);

        % -----------------------------------------------------------------
        % SAVE GLM STATISTICS (beta, p-value, t-statistic)
        % -----------------------------------------------------------------
        niftiwrite(beta_glm,   strcat('GLM_beta_C5MrN_epi', num2str(num_epi), '.nii'));
        niftiwrite(p_beta_glm, strcat('GLM_p_C5MrN_epi',   num2str(num_epi), '.nii'));
        niftiwrite(t_beta_glm, strcat('GLM_t_C5MrN_epi',   num2str(num_epi), '.nii'));

        % Copy geometry for stat volumes
        system(['fslroi ', name_res, ' temp_x_geom.nii.gz 0 ', num2str(P)]);
        system(['fslcpgeom temp_x_geom.nii.gz GLM_beta_C5MrN_epi', num2str(num_epi), '.nii']);
        system(['fslcpgeom temp_x_geom.nii.gz GLM_p_C5MrN_epi',    num2str(num_epi), '.nii']);
        system(['fslcpgeom temp_x_geom.nii.gz GLM_t_C5MrN_epi',    num2str(num_epi), '.nii']);

        system(['gzip GLM_beta_C5MrN_epi', num2str(num_epi), '.nii']);
        system(['gzip GLM_p_C5MrN_epi',    num2str(num_epi), '.nii']);
        system(['gzip GLM_t_C5MrN_epi',    num2str(num_epi), '.nii']);

        % Cleanup intermediate files
        delete(name_res);
        delete('temp_x_geom.nii.gz');
        delete(strcat('data_fit__', name_res));

        clear physio res data_fit beta_glm p_beta_glm t_beta_glm ort_cost_trend_RPs_aCompCor

    end % num_epi

end % k (subjects)

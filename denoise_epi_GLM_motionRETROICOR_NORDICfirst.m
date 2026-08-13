%
% GLM denoising of thermally denoised and realigned fMRI (rN_epi) using
% two alternative design matrices:
%
%   (1) MrN  -- motion only:
%       1 constant + 1 linear trend + 12 motion regressors = 14 regressors
%
%   (2) RMrN -- motion + RETROICOR physiological regressors:
%       1 constant + 1 linear trend + 12 motion + 14 RETROICOR = 28 regressors
%
% Pipeline labels:
%   N  = NORDIC thermal denoising (applied first, before realignment)
%   r  = motion realignment (FSL mcflirt)
%   M  = 12 motion regressors (6 params + 6 first derivatives)
%   R  = 14 RETROICOR regressors (4 cardiac + 4 respiratory + 4 multiplicative
%        + 1 HR*CRF + 1 RVT*RRF), computed with TAPAS-PhysIO toolbox.
%
% Motion regressors: 6 realignment parameters (rx, ry, rz, tx, ty, tz)
% computed by FSL mcflirt, plus their 6 first derivatives. Squared terms
% were excluded to reduce collinearity in the design matrix.
%
% RETROICOR regressors: computed using TAPAS-PhysIO (SPM toolbox) from
% cardiac and respiratory traces temporally aligned to the fMRI signal
% (see BIOPAC_SIEMENS_cardio_resp.m and create_cardio_and_resp_TXT.m).
%
% The temporal mean is restored to the GLM residual. GLM statistics (beta,
% p-value, t-statistic) are also saved as 4D NIfTI volumes.
%
% Required toolboxes:
%   SPM12 (for TAPAS-PhysIO and NIfTI I/O)
%   TAPAS-PhysIO (realignment params + RETROICOR regressors in physio_regressors.mat)
%   fmri_compcor.m (from Mascali et al. 2020 denoising toolbox; used in companion script)
%   GLMfit_GG_function.m (this repository)
%
% Output files per subject/session:
%   GLM_meanPlusRes_RMrN_epi?.nii.gz  -- denoised fMRI (RETROICOR + motion)
%   GLM_dataFit_RMrN_epi?.nii.gz      -- noise estimate
%   GLM_beta/p/t_RMrN_epi?.nii.gz     -- GLM statistics
%   GLM_regr_x_SPM_RMrN_epi?.txt      -- design matrix for SPM
%   GLM_meanPlusRes_MrN_epi?.nii.gz   -- denoised fMRI (motion only)
%   GLM_dataFit_MrN_epi?.nii.gz       -- noise estimate
%   GLM_beta/p/t_MrN_epi?.nii.gz      -- GLM statistics
%   GLM_regr_x_SPM_MrN_epi?.txt       -- design matrix for SPM
%
% giovanni.giulietti@gmail.com [Aug-Sep 2023]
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

addpath(genpath(scriptMascali));
addpath(genpath(scriptGLMfit));

cd(dirEPI);

% =========================================================================
% SUBJECT LIST (exclude subjects with excessive motion)
% =========================================================================
subj = [dir('subj-1'); dir('subj-2'); dir('subj-3'); ...
        dir('subj-4'); dir('subj-5'); dir('subj-6'); dir('subj-7')];

num_subj = length(subj);

% =========================================================================
% MAIN LOOP
% =========================================================================
for k = 1:num_subj

    name_regr_1 = strcat(subj(k).name, '_1');
    cd(dirRegrPhysio)
    if ~exist(name_regr_1, 'dir')
        continue
    end

    for num_epi = 1:3

        % -----------------------------------------------------------------
        % LOAD REGRESSORS FROM TAPAS-PhysIO OUTPUT
        % physio.model.R layout (38 columns):
        %   cols  1-14 : RETROICOR (4 cardiac + 4 resp + 4 multiplicative + HR*CRF + RVT*RRF)
        %   cols 15-20 : 6 realignment parameters
        %   cols 21-26 : 6 first derivatives
        %   cols 27-38 : squared terms (not used; excluded to reduce collinearity)
        % -----------------------------------------------------------------
        cd([dirRegrPhysio, '/', subj(k).name, '_', num2str(num_epi)]);
        load('physio_regressors.mat');

        ort_RETROICOR = physio.model.R(:,  1:14); % 14 RETROICOR regressors
        ort_RPs       = physio.model.R(:, 15:26); % 12 motion regressors

        [T, ~] = size(ort_RPs);

        dirEPI_data = strcat(dirEPI, '/', subj(k).name);
        cd(dirEPI_data);
        rN_epi = strcat('rN_epi', num2str(num_epi), '.nii.gz');

        % =================================================================
        % (1) GLM WITH MOTION + RETROICOR  (RMrN)
        % =================================================================
        % Design matrix: constant + linear trend + 12 RP + 14 RETROICOR = 28
        ort_cost_trend_RPs_RETROICOR = [ones(T,1)  (1:T)'  ort_RPs  ort_RETROICOR];
        [~, P_RM] = size(ort_cost_trend_RPs_RETROICOR);

        % Save design matrix for SPM (without constant)
        ort_for_SPM_RM = ort_cost_trend_RPs_RETROICOR(:, 2:end);
        save(strcat('GLM_regr_x_SPM_RMrN_epi', num2str(num_epi), '.txt'), ...
             'ort_for_SPM_RM', '-ascii')

        fprintf('\n\nRunning GLM (RMrN, 28 regressors) on %s of %s...\n\n', ...
                rN_epi, subj(k).name);
        tic
        [res, data_fit, beta_glm, p_beta_glm, t_beta_glm] = ...
            GLMfit_GG_function(rN_epi, ort_cost_trend_RPs_RETROICOR, 1);
        toc

        name_res = strcat('RMrN_epi', num2str(num_epi), '.nii');
        niftiwrite(res,      name_res);
        niftiwrite(data_fit, strcat('data_fit__', name_res));

        system(['fslcpgeom ', rN_epi, ' ', name_res]);
        system(['fslcpgeom ', rN_epi, ' ', 'data_fit__', name_res]);

        system(['3dcalc -a ', name_res, ' -expr a -nscale -datum short -prefix GLM_meanPlusRes_', name_res]);
        system(['gzip GLM_meanPlusRes_', name_res]);
        system(['3dcalc -a data_fit__', name_res, ' -expr a -nscale -datum short -prefix GLM_dataFit_', name_res]);
        system(['gzip GLM_dataFit_', name_res]);

        niftiwrite(beta_glm,   strcat('GLM_beta_RMrN_epi', num2str(num_epi), '.nii'));
        niftiwrite(p_beta_glm, strcat('GLM_p_RMrN_epi',    num2str(num_epi), '.nii'));
        niftiwrite(t_beta_glm, strcat('GLM_t_RMrN_epi',    num2str(num_epi), '.nii'));

        system(['fslroi ', name_res, ' temp_x_geom.nii.gz 0 ', num2str(P_RM)]);
        system(['fslcpgeom temp_x_geom.nii.gz GLM_beta_RMrN_epi', num2str(num_epi), '.nii']);
        system(['fslcpgeom temp_x_geom.nii.gz GLM_p_RMrN_epi',    num2str(num_epi), '.nii']);
        system(['fslcpgeom temp_x_geom.nii.gz GLM_t_RMrN_epi',    num2str(num_epi), '.nii']);

        system(['gzip GLM_beta_RMrN_epi', num2str(num_epi), '.nii']);
        system(['gzip GLM_p_RMrN_epi',    num2str(num_epi), '.nii']);
        system(['gzip GLM_t_RMrN_epi',    num2str(num_epi), '.nii']);

        delete(name_res);
        delete('temp_x_geom.nii.gz');
        delete(strcat('data_fit__', name_res));

        clear res data_fit beta_glm p_beta_glm t_beta_glm ort_cost_trend_RPs_RETROICOR

        % =================================================================
        % (2) GLM WITH MOTION ONLY  (MrN)
        % =================================================================
        % Design matrix: constant + linear trend + 12 RP = 14
        ort_cost_trend_RPs = [ones(T,1)  (1:T)'  ort_RPs];
        [~, P_M] = size(ort_cost_trend_RPs);

        ort_for_SPM_M = ort_cost_trend_RPs(:, 2:end);
        save(strcat('GLM_regr_x_SPM_MrN_epi', num2str(num_epi), '.txt'), ...
             'ort_for_SPM_M', '-ascii')

        fprintf('\n\nRunning GLM (MrN, 14 regressors) on %s of %s...\n\n', ...
                rN_epi, subj(k).name);
        tic
        [res2, data_fit2, beta_glm2, p_beta_glm2, t_beta_glm2] = ...
            GLMfit_GG_function(rN_epi, ort_cost_trend_RPs, 1);
        toc

        name_res2 = strcat('MrN_epi', num2str(num_epi), '.nii');
        niftiwrite(res2,       name_res2);
        niftiwrite(data_fit2, strcat('data_fit__', name_res2));

        system(['fslcpgeom ', rN_epi, ' ', name_res2]);
        system(['fslcpgeom ', rN_epi, ' ', 'data_fit__', name_res2]);

        system(['3dcalc -a ', name_res2, ' -expr a -nscale -datum short -prefix GLM_meanPlusRes_', name_res2]);
        system(['gzip GLM_meanPlusRes_', name_res2]);
        system(['3dcalc -a data_fit__', name_res2, ' -expr a -nscale -datum short -prefix GLM_dataFit_', name_res2]);
        system(['gzip GLM_dataFit_', name_res2]);

        niftiwrite(beta_glm2,   strcat('GLM_beta_MrN_epi', num2str(num_epi), '.nii'));
        niftiwrite(p_beta_glm2, strcat('GLM_p_MrN_epi',    num2str(num_epi), '.nii'));
        niftiwrite(t_beta_glm2, strcat('GLM_t_MrN_epi',    num2str(num_epi), '.nii'));

        system(['fslroi ', name_res2, ' temp_x_geom2.nii.gz 0 ', num2str(P_M)]);
        system(['fslcpgeom temp_x_geom2.nii.gz GLM_beta_MrN_epi', num2str(num_epi), '.nii']);
        system(['fslcpgeom temp_x_geom2.nii.gz GLM_p_MrN_epi',    num2str(num_epi), '.nii']);
        system(['fslcpgeom temp_x_geom2.nii.gz GLM_t_MrN_epi',    num2str(num_epi), '.nii']);

        system(['gzip GLM_beta_MrN_epi', num2str(num_epi), '.nii']);
        system(['gzip GLM_p_MrN_epi',    num2str(num_epi), '.nii']);
        system(['gzip GLM_t_MrN_epi',    num2str(num_epi), '.nii']);

        delete(name_res2);
        delete('temp_x_geom2.nii.gz');
        delete(strcat('data_fit__', name_res2));

        clear physio res2 data_fit2 beta_glm2 p_beta_glm2 t_beta_glm2 ort_cost_trend_RPs

    end % num_epi

end % k (subjects)

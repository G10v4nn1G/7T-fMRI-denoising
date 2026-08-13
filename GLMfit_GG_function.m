function [res, data_fit, beta_glm, p_beta_glm, t_beta_glm] = GLMfit_GG_function(data, X, restoremean)
%
% GLM denoising of 4D fMRI data using MATLAB glmfit/glmval.
%
% This function computes a General Linear Model (GLM) fit on a 4D fMRI
% volume, voxel by voxel, and returns the GLM residual (denoised fMRI),
% the fitted signal (noise estimate), and GLM statistics (beta, p-value,
% t-statistic) for each regressor.
%
% Unlike solutions based on mldivide (\), glmfit also provides regressor
% statistics, which allow spatial mapping of noise regressor effects.
%
% Usage:
%   [res, data_fit, beta_glm, p_beta_glm, t_beta_glm] = ...
%       GLMfit_GG_function(data, X, restoremean)
%
% Inputs:
%   data        - Path to a 4D NIfTI file (string), e.g. 'rN_epi1.nii.gz'
%   X           - Design matrix (T x P), where T = number of time points
%                 and P = number of regressors. The matrix must include the
%                 constant and linear trend columns (Constant='off' in glmfit).
%   restoremean - Scalar flag: if 1, the temporal mean is added back to the
%                 GLM residual (standard practice for tSNR computation).
%
% Outputs:
%   res         - 4D array (same size as data): GLM residual (denoised fMRI),
%                 with temporal mean restored if restoremean=1.
%   data_fit    - 4D array: fitted signal (noise estimate = X*beta).
%                 If restoremean=1, the temporal mean is subtracted so that
%                 data_fit represents pure noise fluctuations around zero.
%   beta_glm    - 4D array (x,y,z,P): GLM beta coefficients.
%   p_beta_glm  - 4D array (x,y,z,P): p-values for each beta.
%   t_beta_glm  - 4D array (x,y,z,P): t-statistics for each beta.
%
% Notes:
%   - Background voxels (temporal mean < 100) are skipped to save computation time.
%   - SPM functions spm_vol and spm_read_vols are used to read NIfTI files.
%   - The GLM is solved as: Y = X*beta + error, with Gaussian distribution
%     and identity link, equivalent to ordinary least squares (mldivide).
%
% giovanni.giulietti@gmail.com [Jul-Aug 2023]
%

[~, name]  = fileparts(data);
name       = remove_nii_ext(name);
[~, hdr]   = evalc('spm_vol(data);');
data       = spm_read_vols(hdr);

data_dims  = size(data);   % [x, y, z, T]
X_dims     = size(X);      % [T, P]

beta_glm   = zeros(data_dims(1), data_dims(2), data_dims(3), X_dims(2));
p_beta_glm = zeros(data_dims(1), data_dims(2), data_dims(3), X_dims(2));
t_beta_glm = zeros(data_dims(1), data_dims(2), data_dims(3), X_dims(2));
data_fit   = zeros(data_dims(1), data_dims(2), data_dims(3), data_dims(4));
res        = zeros(data_dims(1), data_dims(2), data_dims(3), data_dims(4));

% Voxel-wise GLM fitting
for i = 1:data_dims(1)
    for j = 1:data_dims(2)
        for k = 1:data_dims(3)

            timeSeries_VOXijk = squeeze(data(i,j,k,:));

            % Skip background voxels (heuristic threshold)
            if mean(timeSeries_VOXijk) < 100
                continue
            end

            % GLM fit using Gaussian distribution, no additional constant
            % (constant is already included as a column in X)
            [b_glmfit, ~, stats] = glmfit(X, timeSeries_VOXijk, 'normal', ...
                                          'Link', 'identity', 'Constant', 'off');

            beta_glm(i,j,k,:)   = b_glmfit;
            p_beta_glm(i,j,k,:) = stats.p;
            t_beta_glm(i,j,k,:) = stats.t;

            % Fitted signal (noise) and residual (denoised fMRI)
            data_fit(i,j,k,:) = glmval(b_glmfit, X, 'identity', 'Constant', 'off');
            res(i,j,k,:)      = data(i,j,k,:) - data_fit(i,j,k,:);

        end % z
    end % y
end % x

if restoremean
    MEAN      = mean(data, 4);
    data_fit  = data_fit - MEAN; % noise with zero mean
    res       = MEAN + res;      % denoised fMRI with mean restored
end

return
end

% -------------------------------------------------------------------------
function s = remove_nii_ext(s)
% Remove .nii or .nii.gz extension from filename string
indx = strfind(s, '.nii');
if ~isempty(indx)
    s(indx:end) = [];
end
return
end

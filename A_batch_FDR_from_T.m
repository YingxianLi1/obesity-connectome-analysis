% A_batch_FDR_from_T.m
% Purpose:
%   Batch FDR-threshold voxelwise t-maps (one-tailed, positive direction by default).
%   Input:  *_T.nii or *_T.nii.gz files in a directory
%   Output: thresholded t-map + binary mask saved to <out_dir>
%
% Dependencies:
%   - SPM12 on MATLAB path (spm_vol, spm_read_vols, spm_Tcdf, spm_P_FDR, spm_write_vol)
%
% Notes:
%   - This script applies voxelwise FDR across *positive* t-values only (one-tailed).
%   - For reproducibility, make sure 'df' matches your normative connectome sample size (N-1).
%
% Author: (you can add name / year)
% License: MIT (recommended)

clear; clc;

%% ========================== User settings ==========================
% Project root: by default use the folder where this script lives
script_dir = fileparts(mfilename('fullpath'));
proj_root  = script_dir;  % adjust if you prefer: fileparts(script_dir)

% Input / Output directories (relative paths are public-repo friendly)
in_dir  = fullfile(proj_root, 'data', 'seed_maps_out');   % <- put *_T.nii(.gz) here
out_dir = fullfile(in_dir, 'FDR');                        % output folder
if ~exist(out_dir, 'dir'); mkdir(out_dir); end

% Degrees of freedom (df = N - 1). Example: N=1000 -> df=999
df = 999;

% File pattern
file_pattern = '*_T.nii.gz';        % supports .nii.gz
alt_pattern  = '*_T.nii';           % also allow .nii

% FDR alpha
alpha = 0.05;

% Mode switches (keep simple for reviewers)
do_positive_one_tailed = true;      % recommended
do_negative_one_tailed = false;     % optional
do_two_tailed         = false;      % optional (mutually exclusive with above ideally)

% Logging
verbose_list_files = true;
%% ===================================================================

%% ------------------------- Dependency checks ------------------------
if exist('spm', 'file') ~= 2
    error('SPM12 not found on MATLAB path. Please add SPM12 (addpath) before running.');
end
if exist('spm_Tcdf', 'file') ~= 2 || exist('spm_P_FDR', 'file') ~= 2
    error('SPM functions spm_Tcdf/spm_P_FDR not found. Check your SPM12 installation/path.');
end

%% ---------------------------- Gather files --------------------------
t_list = dir(fullfile(in_dir, file_pattern));
t_list2 = dir(fullfile(in_dir, alt_pattern));
t_list = [t_list; t_list2]; %#ok<AGROW>

fprintf('[INFO] Input dir: %s\n', in_dir);
fprintf('[INFO] Output dir: %s\n', out_dir);
fprintf('[INFO] Found %d T-map files.\n', numel(t_list));

if verbose_list_files
    for i = 1:numel(t_list)
        fprintf('  - %s\n', t_list(i).name);
    end
end

if isempty(t_list)
    error('No T-map files found. Expected pattern: %s (or %s)', file_pattern, alt_pattern);
end

%% ----------------------------- Main loop ----------------------------
for i = 1:numel(t_list)
    tpath = fullfile(t_list(i).folder, t_list(i).name);

    % Parse base name robustly:
    % Example: xxx_T.nii.gz -> xxx
    [~, base, ext] = fileparts(tpath); %#ok<ASGLU>
    % If double extension (.nii.gz), base is "xxx_T.nii" -> strip ".nii"
    if endsWith(base, '.nii', 'IgnoreCase', true)
        base = extractBefore(base, '.nii');
    end
    % Remove trailing "_T" if present
    if endsWith(base, '_T', 'IgnoreCase', true)
        ROI = extractBefore(base, '_T');
    else
        ROI = base;
    end

    fprintf('\n[INFO] (%d/%d) Processing: %s\n', i, numel(t_list), ROI);

    % Read T map
    V = spm_vol(tpath);
    X = spm_read_vols(V);

    % Safety mask for valid voxels
    valid = ~isnan(X) & ~isinf(X);

    % ---------------- Positive one-tailed FDR ----------------
    if do_positive_one_tailed
        pos = find(valid & (X > 0));
        if ~isempty(pos)
            P_unc = 1 - spm_Tcdf(X(pos), df);   % one-tailed p for positive T
            P_fdr = fdr_adjust_spm(P_unc);

            thr = zeros(size(X));
            thr(pos(P_fdr < alpha)) = X(pos(P_fdr < alpha));

            Vout = V;
            Vout.fname = fullfile(out_dir, sprintf('%s_spmT_pos_FDR.nii', ROI));
            spm_write_vol(Vout, thr);

            M = thr > 0;
            Vout.fname = fullfile(out_dir, sprintf('%s_spmT_pos_FDR_mask.nii', ROI));
            spm_write_vol(Vout, M);

            fprintf('[OK] pos one-tailed: tested=%d, significant=%d (alpha=%.3f)\n', ...
                numel(pos), nnz(M), alpha);
        else
            warning('[WARN] %s: no positive voxels found.', ROI);
        end
    end

    % ---------------- Negative one-tailed FDR (optional) ----------------
    if do_negative_one_tailed
        neg = find(valid & (X < 0));
        if ~isempty(neg)
            % Convert to positive tail by using -X
            P_unc = 1 - spm_Tcdf(-X(neg), df);
            P_fdr = fdr_adjust_spm(P_unc);

            thr = zeros(size(X));
            thr(neg(P_fdr < alpha)) = X(neg(P_fdr < alpha)); % keep negative sign

            Vout = V;
            Vout.fname = fullfile(out_dir, sprintf('%s_spmT_neg_FDR.nii', ROI));
            spm_write_vol(Vout, thr);

            M = thr < 0;
            Vout.fname = fullfile(out_dir, sprintf('%s_spmT_neg_FDR_mask.nii', ROI));
            spm_write_vol(Vout, M);

            fprintf('[OK] neg one-tailed: tested=%d, significant=%d (alpha=%.3f)\n', ...
                numel(neg), nnz(M), alpha);
        else
            warning('[WARN] %s: no negative voxels found.', ROI);
        end
    end

    % ---------------- Two-tailed FDR (optional) ----------------
    if do_two_tailed
        idx = find(valid);
        if ~isempty(idx)
            absT = abs(X(idx));
            P_unc = 2 * (1 - spm_Tcdf(absT, df));   % two-tailed p
            P_fdr = fdr_adjust_spm(P_unc);

            M = false(size(X));
            M(idx(P_fdr < alpha)) = true;

            thr = zeros(size(X));
            thr(M) = X(M);

            Vout = V;
            Vout.fname = fullfile(out_dir, sprintf('%s_spmT_twoTail_FDR.nii', ROI));
            spm_write_vol(Vout, thr);

            Vout.fname = fullfile(out_dir, sprintf('%s_spmT_twoTail_FDR_mask.nii', ROI));
            spm_write_vol(Vout, M);

            fprintf('[OK] two-tailed: tested=%d, significant=%d (alpha=%.3f)\n', ...
                numel(idx), nnz(M), alpha);
        else
            warning('[WARN] %s: no valid voxels found.', ROI);
        end
    end

end

fprintf('\n[DONE] FDR outputs saved to: %s\n', out_dir);

%% ============================ Functions =============================
function P_fdr = fdr_adjust_spm(P_unc)
% FDR adjust using SPM's spm_P_FDR with stable ordering.
    [P_sorted, si] = sort(P_unc(:), 'ascend');
    P_sorted_fdr   = spm_P_FDR(P_sorted);
    P_fdr = zeros(size(P_unc));
    P_fdr(si) = P_sorted_fdr;
end

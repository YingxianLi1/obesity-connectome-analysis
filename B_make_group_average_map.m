% B_make_group_average_map.m
% Purpose:
%   Aggregate study-level binary masks into a voxelwise probability map,
%   apply a probability threshold, remove small clusters, and save result.
%
% Input:
%   <fdr_dir> contains *_spmT_pos_FDR_mask.nii (binary masks)
% Output:
%   <out_dir>/avg_prob_thrX_clustY.nii   (float probability map, thresholded)
%   <out_dir>/avg_prob_thrX_clustY_mask.nii (binary mask)
%
% Dependencies:
%   - SPM12 on MATLAB path (spm_vol, spm_read_vols, spm_write_vol)
%   - bwlabeln (Image Processing Toolbox) for cluster filtering
%
% Notes:
%   - Cluster filtering is applied after probability thresholding.
%   - Connectivity uses 6-neighborhood by default.
%
% License: MIT (recommended)

clear; clc;

%% ========================== User settings ==========================
script_dir = fileparts(mfilename('fullpath'));
proj_root  = script_dir;  % adjust if needed

% Input directory containing FDR masks
fdr_dir = fullfile(proj_root, 'data', 'seed_maps_out', 'FDR');

% Output directory
out_dir = fullfile(fdr_dir, 'Average_probability_map');
if ~exist(out_dir, 'dir'); mkdir(out_dir); end

% File pattern (positive one-tailed masks from script A)
mask_pattern = '*_spmT_pos_FDR_mask.nii';

% Threshold and clustering
prob_thr    = 0.60;   % voxelwise probability threshold (e.g., 0.50 or 0.60)
min_cluster = 5;      % minimum cluster size in voxels (e.g., 5, 10, 30)
conn        = 6;      % 6, 18, or 26 connectivity

% Output naming
save_binary_mask = true;

%% ===================================================================

%% ------------------------- Dependency checks ------------------------
if exist('spm', 'file') ~= 2
    error('SPM12 not found on MATLAB path. Please add SPM12 (addpath) before running.');
end
if exist('bwlabeln', 'file') ~= 2
    error('bwlabeln not found (Image Processing Toolbox required) for cluster filtering.');
end

%% ---------------------------- Gather files --------------------------
mask_files = dir(fullfile(fdr_dir, mask_pattern));
fprintf('[INFO] FDR dir: %s\n', fdr_dir);
fprintf('[INFO] Output dir: %s\n', out_dir);
fprintf('[INFO] Found %d mask files matching: %s\n', numel(mask_files), mask_pattern);

if isempty(mask_files)
    error('No mask files found in %s with pattern %s', fdr_dir, mask_pattern);
end

%% ------------------------- Accumulate masks -------------------------
sum_matrix = [];
Vref = [];

for i = 1:numel(mask_files)
    fpath = fullfile(mask_files(i).folder, mask_files(i).name);
    V = spm_vol(fpath);
    Y = spm_read_vols(V);

    % Ensure binary
    Y = (Y > 0);

    if isempty(sum_matrix)
        sum_matrix = zeros(size(Y));
        Vref = V;
    else
        if ~isequal(size(Y), size(sum_matrix))
            error('Mask size mismatch at file %s. Ensure all masks are in the same space.', mask_files(i).name);
        end
    end

    sum_matrix = sum_matrix + Y;
end

Nstudy = numel(mask_files);
avg_prob = sum_matrix / Nstudy;   % voxelwise probability [0,1]

%% --------------------- Threshold + cluster filter -------------------
thr_prob = avg_prob;
thr_prob(thr_prob < prob_thr) = 0;

BW = thr_prob > 0;
if any(BW(:))
    [L, nlab] = bwlabeln(BW, conn);
    removed = 0;
    for j = 1:nlab
        if nnz(L == j) < min_cluster
            thr_prob(L == j) = 0;
            removed = removed + 1;
        end
    end
else
    nlab = 0;
    removed = 0;
end

%% ----------------------------- Save --------------------------------
thr_str = strrep(sprintf('%.2f', prob_thr), '.', 'p');  % 0.60 -> 0p60
out_prob = fullfile(out_dir, sprintf('avg_prob_thr%s_clust%d.nii', thr_str, min_cluster));
out_mask = fullfile(out_dir, sprintf('avg_prob_thr%s_clust%d_mask.nii', thr_str, min_cluster));

Vout = Vref;
Vout.fname = out_prob;
Vout.dt = [16 0]; % float32/double-like storage (SPM will handle)
spm_write_vol(Vout, thr_prob);

if save_binary_mask
    Vout.fname = out_mask;
    spm_write_vol(Vout, thr_prob > 0);
end

%% ----------------------------- Log ---------------------------------
fprintf('[DONE] Saved probability map: %s\n', out_prob);
if save_binary_mask
    fprintf('[DONE] Saved binary mask:     %s\n', out_mask);
end
fprintf('[INFO] Studies (masks) = %d\n', Nstudy);
fprintf('[INFO] Probability threshold = %.2f\n', prob_thr);
fprintf('[INFO] Connectivity = %d, min cluster size = %d voxels\n', conn, min_cluster);
fprintf('[INFO] Clusters found = %d, clusters removed (too small) = %d\n', nlab, removed);
fprintf('[INFO] Nonzero voxels after filtering = %d\n', nnz(thr_prob > 0));

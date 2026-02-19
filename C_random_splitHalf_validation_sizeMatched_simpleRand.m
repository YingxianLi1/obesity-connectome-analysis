% C_random_splitHalf_validation_sizeMatched_simpleRand.m
% Purpose:
%   Split-half stability + size-matched random mask test for spatial specificity.
%
% Real data:
%   - randomly split study-level masks into two halves
%   - average each half -> threshold + cluster -> binary networks
%   - compute Dice between halves
%
% Null data:
%   - generate size-matched random masks for each study within a brain mask
%   - same split-half procedure -> Dice_null
%
% Output:
%   - results .mat/.csv + figures (.png) saved to <out_dir>
%
% Dependencies:
%   - SPM12 (spm_vol, spm_read_vols)
%   - bwlabeln (Image Processing Toolbox)
%
% License: MIT (recommended)

clear; clc;

%% ========================== User settings ==========================
script_dir = fileparts(mfilename('fullpath'));
proj_root  = script_dir;  % adjust if needed

% Input: study-level masks (from script A)
fdr_dir = fullfile(proj_root, 'data', 'seed_maps_out', 'FDR');
mask_pattern = '*_spmT_pos_FDR_mask.nii';

% Input: group probability map (from script B)
prob_dir = fullfile(fdr_dir, 'Average_probability_map');

% Use the same threshold/cluster parameters as the main analysis (must match B)
prob_thr    = 0.50;
min_cluster = 10;
conn        = 6;

% Brain mask (defines where random masks can be sampled)
% Put your mask here: data/masks/MNI152_T1_2mm_brain_mask_dil.nii(.gz)
brainmask_path = fullfile(proj_root, 'data', 'masks', 'MNI152_T1_2mm_brain_mask_dil.nii.gz');

% Split-half settings
num_iterations = 200;   % recommended 200-500
verbose_step   = 10;    % print progress every N iterations

% Reproducibility
rng_seed = 20260219;    % change if you want, but keep fixed for public repo reproducibility

% Output folder
out_dir = fullfile(proj_root, 'results', 'split_half_validation');
if ~exist(out_dir, 'dir'); mkdir(out_dir); end
%% ===================================================================

%% ------------------------- Dependency checks ------------------------
if exist('spm', 'file') ~= 2
    error('SPM12 not found on MATLAB path. Please add SPM12 (addpath) before running.');
end
if exist('bwlabeln', 'file') ~= 2
    error('bwlabeln not found (Image Processing Toolbox required).');
end

%% ------------------------- Locate group map -------------------------
thr_str = strrep(sprintf('%.2f', prob_thr), '.', 'p');  % 0.50 -> 0p50
real_avg = fullfile(prob_dir, sprintf('avg_prob_thr%s_clust%d.nii', thr_str, min_cluster));
if ~exist(real_avg, 'file')
    error(['Group probability map not found:\n  %s\n' ...
           'Please run B_make_group_average_map.m first, or check prob_thr/min_cluster.'], real_avg);
end

%% ------------------- Ensure brainmask is unzipped -------------------
brainmask_path = ensure_unzipped(brainmask_path);

%% ---------------------------- Read masks ----------------------------
mask_files = dir(fullfile(fdr_dir, mask_pattern));
if isempty(mask_files)
    error('No study-level masks found in %s with pattern %s', fdr_dir, mask_pattern);
end
Nstudy = numel(mask_files);
fprintf('[INFO] Found %d study masks.\n', Nstudy);

%% ---------------------- Read brain mask & avg -----------------------
Vmask = spm_vol(brainmask_path);
M = spm_read_vols(Vmask) > 0;

Vreal = spm_vol(real_avg);
R = spm_read_vols(Vreal);
Rbin = R > 0;

if ~isequal(size(M), size(Rbin))
    error('brainmask and real_avg size mismatch. Ensure they are in the same space (e.g., 2mm MNI).');
end

idxM = find(M);
nBrainVox = numel(idxM);
fprintf('[INFO] Brain-mask voxels: %d\n', nBrainVox);

%% ------------------- Load each study mask + size --------------------
Vref = [];
real_sizes = zeros(Nstudy,1);
real_masks_cell = cell(Nstudy,1);

for i = 1:Nstudy
    fpath = fullfile(mask_files(i).folder, mask_files(i).name);
    Vi = spm_vol(fpath);
    Yi = spm_read_vols(Vi) > 0;

    if isempty(Vref), Vref = Vi; end
    if ~isequal(size(Yi), size(M))
        error('Study mask size mismatch at #%d (%s).', i, mask_files(i).name);
    end

    Yi = Yi & M;                 % enforce brain mask
    real_masks_cell{i} = Yi;
    real_sizes(i) = nnz(Yi);
end

fprintf('[INFO] Study mask voxel counts: min=%d, max=%d, median=%d\n', ...
    min(real_sizes), max(real_sizes), median(real_sizes));

%% -------------------- Sanity check group map ------------------------
% Recompute group average from study masks and compare to saved avg map after thresholding
sum_real = zeros(size(M));
for i = 1:Nstudy
    sum_real = sum_real + real_masks_cell{i};
end
avg_real = sum_real / Nstudy;

RealBin_recomputed = threshold_and_cluster(avg_real, prob_thr, min_cluster, conn);
dice_self = dice_coeff(Rbin, RealBin_recomputed);

fprintf('[CHECK] Dice(saved group map vs recomputed) = %.4f\n', dice_self);

%% ------------------------- Split-half test --------------------------
rng(rng_seed);  % fixed seed for reproducibility

dice_real_split = zeros(num_iterations,1);
dice_null_split = zeros(num_iterations,1);

fprintf('\n[INFO] Starting split-half validation: iters=%d, seed=%d\n', num_iterations, rng_seed);
fprintf('[INFO] prob_thr=%.2f, min_cluster=%d, conn=%d\n\n', prob_thr, min_cluster, conn);

for it = 1:num_iterations
    % 1) random split
    perm_idx = randperm(Nstudy);
    n1 = floor(Nstudy/2);
    idx_half1 = perm_idx(1:n1);
    idx_half2 = perm_idx(n1+1:end);

    % 2) Real halves
    sum_half1_real = zeros(size(M));
    sum_half2_real = zeros(size(M));

    for k = 1:numel(idx_half1)
        s = idx_half1(k);
        sum_half1_real = sum_half1_real + real_masks_cell{s};
    end
    for k = 1:numel(idx_half2)
        s = idx_half2(k);
        sum_half2_real = sum_half2_real + real_masks_cell{s};
    end

    avg_half1_real = sum_half1_real / numel(idx_half1);
    avg_half2_real = sum_half2_real / numel(idx_half2);

    Half1_real_bin = threshold_and_cluster(avg_half1_real, prob_thr, min_cluster, conn);
    Half2_real_bin = threshold_and_cluster(avg_half2_real, prob_thr, min_cluster, conn);

    dice_real_split(it) = dice_coeff(Half1_real_bin, Half2_real_bin);

    % 3) Null halves (size-matched random masks)
    sum_half1_rand = zeros(size(M));
    sum_half2_rand = zeros(size(M));

    for k = 1:numel(idx_half1)
        s = idx_half1(k);
        target = real_sizes(s);
        if target <= 0, continue; end
        Rmask = generate_size_matched_random_mask(M, idxM, target);
        sum_half1_rand = sum_half1_rand + Rmask;
    end

    for k = 1:numel(idx_half2)
        s = idx_half2(k);
        target = real_sizes(s);
        if target <= 0, continue; end
        Rmask = generate_size_matched_random_mask(M, idxM, target);
        sum_half2_rand = sum_half2_rand + Rmask;
    end

    avg_half1_rand = sum_half1_rand / numel(idx_half1);
    avg_half2_rand = sum_half2_rand / numel(idx_half2);

    Half1_rand_bin = threshold_and_cluster(avg_half1_rand, prob_thr, min_cluster, conn);
    Half2_rand_bin = threshold_and_cluster(avg_half2_rand, prob_thr, min_cluster, conn);

    dice_null_split(it) = dice_coeff(Half1_rand_bin, Half2_rand_bin);

    if mod(it, verbose_step) == 0
        fprintf('[PROGRESS] %d/%d: Dice_real=%.3f, Dice_null=%.3f\n', ...
            it, num_iterations, dice_real_split(it), dice_null_split(it));
    end
end

%% ---------------------------- Summary stats -------------------------
mean_real = mean(dice_real_split);
mean_null = mean(dice_null_split);
med_real  = median(dice_real_split);
med_null  = median(dice_null_split);

% empirical one-sided p-value (right tail): null >= mean(real)
p_emp = (sum(dice_null_split >= mean_real) + 1) / (num_iterations + 1);

fprintf('\n=== Split-half validation results ===\n');
fprintf('Real Dice: mean=%.4f, median=%.4f\n', mean_real, med_real);
fprintf('Null Dice: mean=%.4f, median=%.4f\n', mean_null, med_null);
fprintf('Empirical p (null >= mean_real, right-tail) = %.5f (iters=%d)\n', p_emp, num_iterations);

%% ------------------------------ Save --------------------------------
tag = sprintf('thr%s_clust%d_conn%d_it%d_seed%d', thr_str, min_cluster, conn, num_iterations, rng_seed);

% Save MAT
save(fullfile(out_dir, ['splitHalf_' tag '.mat']), ...
    'dice_real_split','dice_null_split','mean_real','mean_null','med_real','med_null','p_emp', ...
    'prob_thr','min_cluster','conn','num_iterations','rng_seed','Nstudy','dice_self', ...
    'fdr_dir','real_avg','brainmask_path');

% Save CSV
T = table((1:num_iterations)', dice_real_split, dice_null_split, ...
    'VariableNames', {'Iteration','Dice_real','Dice_null'});
writetable(T, fullfile(out_dir, ['splitHalf_' tag '.csv']));

% Save a one-line summary txt (nice for OSF)
fid = fopen(fullfile(out_dir, ['splitHalf_' tag '_summary.txt']), 'w');
fprintf(fid, 'Split-half validation summary\n');
fprintf(fid, 'Nstudy=%d, iters=%d, seed=%d\n', Nstudy, num_iterations, rng_seed);
fprintf(fid, 'prob_thr=%.2f, min_cluster=%d, conn=%d\n', prob_thr, min_cluster, conn);
fp

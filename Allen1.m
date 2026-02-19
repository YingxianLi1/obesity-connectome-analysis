clc;
clear;

%% Path settings (relative paths)
mask_path = 'data/atlases/BN_Atlas_246_3mm.nii';
subject_path = 'data/features/Allen_meanT_rawPos.nii';

%% Basic file check
if ~exist(mask_path,'file')
    error('Atlas file not found.');
end
if ~exist(subject_path,'file')
    error('Feature image not found.');
end

%% Load atlas
mask = load_nii(mask_path);
mask_img = mask.img;

%% Load feature image
subject = load_nii(subject_path);
subject_img = subject.img;

%% Compute ROI mean values
for i = 1:246
    ROIfeature(1,i) = mean(subject_img(mask_img==i));
end

ROIfeature = ROIfeature';

%% Save result
if ~exist('Results','dir')
    mkdir('Results');
end

save('Results/ROIfeature_BN246.mat','ROIfeature');


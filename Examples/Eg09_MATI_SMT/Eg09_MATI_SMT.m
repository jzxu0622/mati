%% DA  SMT using dictionary-matching fitting method
clear all ; 
% add the path to the 3rd party software (NIfTI reader)
addpath(genpath(fullfile(mati.Tools.pathMATI,'External')))
b0max = 0.02 ; 

%% Load image, mask, and gradient information
data_nii = load_untouch_nii('sub-01_ses-01_dwi.nii.gz') ; 
mask_nii = load_untouch_nii('sub-01_ses-01_dwi_mask.nii.gz') ; 
bvals = load('sub-01_ses-01_dwi_bvals.txt') /1e3 ; bvals(bvals<b0max) = 0 ; 
bvecs = load('sub-01_ses-01_dwi_bvecs.txt') ; 

%% Create an ImageData object
acqData = mati.ImageData(single(data_nii.img), [], mask_nii.img) ; 

%% Generate DiffusionPulseSequence objects
Nb = length(bvals) ; 
acqPulse = mati.DiffusionPulseSequence(Nb, ...
    'b',  bvals, ...
    'shape', repmat("tpgse",[Nb,1]), ...
    'delta', ones(size(bvals)) * 12, ...
    'trise', ones(size(bvals)) * 0.9, ...
    'Delta', ones(size(bvals)) * 32 ...
    ) ; 

%% Signal Model object
structure.modelName = 'SMT_vax_Dax' ; 
model = mati.dMRI(structure, acqPulse) ; 

%% Create a data fitting object
fitOpts.flag.deivim = 'n' ;     % no need to remove ivim influences here 
% fitOpts.flag.normalization = 'y' ; 
fitPars = mati.FitPars(model, fitOpts) ;    % FitPars object

%% Data fitting
fitOut = fitPars.Fit(acqData) ; 

%% Visualization of results
mati.Tools.ShowImage(fitOut.vax,'n_rot',-1) 

%% End

%% Example of performing EXCHANGE fitting
% This example shows how to fit the EXCHANGE method to dMRI data to extract microstructural parameters such as
%       mean cell size $d$, apparent intracellular volume fraction $v_{in}$, intra- and extra-cellular
%       diffusion coefficients $D_{in}$ and $D_{ex}$. 
% 
% *Reference* 
% 
% The main reference that should be cited when using the code in this script is
% 
% # The MATI code.  https://github.com/jzxu0622/mati 
% # Xu J, et al. MATI: A GPU-accelerated toolbox for microstructural diffusion MRI simulation and data fitting with a graphical user interface. Magn Reson Imaging. 2025 Oct:122:110428. PubMed PMID: 40419173.
% # Shi D, et al. Comprehensive characterization of tumor therapeutic response via simultaneous mapping of cell size, density, and transcytolemmal water exchange. Magn Reson Imaging. 2025 Oct:122:110433. PubMed PMID: 40460946. 
% 
% *Comments or questions?* 
% 
% Please send your comments or questions to Junzhong (JZ) Xu (junzhong.xu@vanderbilt.edu)


%% Preliminary
clear all ; close all ; 
% Add the MATI folder to the search path
% For example: addpath('C:\Users\YourName\AppData\Roaming\MathWorks\MATLAB Add-Ons\Apps\MATI') ; 

% add the path to the 3rd party software
addpath(genpath(fullfile(mati.Tools.pathMATI,'External')))
% data path
dirPatient = fullfile('.', 'SamplePatientData') ;       % patient data folder
dirData = fullfile('..', 'Eg02_IMPULSED', 'SamplePatientData') ; % this example uses the same image data as Eg02_IMPULSED  
dirResults = fullfile(dirPatient, 'matiFitResults') ;  % fitted results will be in a sub-folder "FittedResults" in the patient folder

%% load data & mask 
% There are two options for the input data format: Stacked data and non-stacked data. Here we choose option#1 by default.
% # Stacked data: you can first merge all diffusion MRI data into a single stacked data set. It is highly recommended to perform corrections for distorotions and motion. 
% # Non-Stacked data: Because PGSE and OGSE (n=1 and n=2) are acquired in separate scans, you can load the data separatedly. 
% IMPORTANT: Ensure the order of your data is consistent with your pulse sequence order. 
% 
flag.loadStackedData = 'y' ; 
if flag.loadStackedData == 'y'
    % stacked data
    Data_nii = load_nii(fullfile(dirData, 'Data.nii.gz')) ; acqImg = Data_nii.img ; 
else
    N0_nii = load_nii(fullfile(dirData, 'N0.nii.gz')) ; N1_nii = load_nii(fullfile(dirData, 'N1.nii.gz')) ; N2_nii = load_nii(fullfile(dirData, 'N2.nii.gz')) ; 
    acqImg = cat(4, N0_nii.img, N1_nii.img, N2_nii.img) ; 
end

% load a pre-drawn mask for the VOI (volume of interest e.g., lesions). You can draw lesion VOIs using your preferred software or using the MATLAB app of MATI GUI to draw the VOI mask. 
mask_nii = load_nii(fullfile(dirData, 'Mask.nii.gz')) ; mask = mask_nii.img ; 


%% Generate DiffusionPulseSequence object
% There are two options. Here we choose option#1 by default. 
% # Pre-defined pulse sequence. If your followed a published protocol, you can directly load a diffusion pulse sequence object
% # User-defined pulse sequence. If you are using your own pulse sequence, you can specify your pulse sequence parameters here to create your own diffusion pulse sequence object. 
%
flag.loadPresetPulse = 'y' ; 
if flag.loadPresetPulse == 'y'
    acqPulse = mati.Physics.PresetPulse('impulsed_human_65mTm') ; 
else
    Nacq = 16 ;          % total number of acquisition points
    acqPulse = mati.DiffusionPulseSequence(Nacq,...
        'TE',               110,...                 % echo time [ms]
        'delta',            [ones(1,7)*12.9, ones(1,5)*40.9, ones(1,4)*40.9],...                  % gradient duration [ms]
        'Delta',            [ones(1,7)*74, ones(1,5)*51.4, ones(1,4)*51.4],...                  % separation of two gradients [ms]
        'b',                  [[0:0.25:1, 1.4, 1.8], 0:0.25:1, [0,0.1, 0.2, 0.3]], ...      % b value [ms/μm^2]
        'n',                  [zeros(1,7), ones(1,5), ones(1,4)*2],...             % number of oscillating cycles
        'shape',         [repmat("tpgse",[1,7]), repmat("tcos",[1,5]), repmat("tcos",[1,4])],...                 % gradient waveform shape
        'gdir',             [1 0 0],...              % gradient directions. It should be a Nx3 matrix
        'trise',            0.9) ;                  % gradient rise time [ms]
end
            
%% Create a signal model object
% Create an EXCHANGE object. Choose which specific model to use. Note that the current EXCHANGE can fit up to five parameters, i..e, $v_{in}$, $d$, $D_{ex}$, $D_{in}$, and $k_{in}$. 
% Individual parameters could be fixed during fitting to enhance the fitting precision of other parameters. 
% There are three EXCHANGE models. It is recommended to use option#1 (EXCHANGE_vin_d_Dex_KIN) for typical EXCHANGE data on regular clinical MRI scanners.
% # EXCHANGE_vin_d_Dex_kin
% # EXCHANGE_vin_d_Dex_Din_kin

% tissue structure
structure.geometry = 'sphere' ;         % model cells as spheres
% model 
nmodel = 1 ; 
switch nmodel
    case 1, structure.modelName = 'EXCHANGE_vin_d_Dex_kin' ; model = mati.EXCHANGE(structure, acqPulse) ;
    case 2, structure.modelName = 'EXCHANGE_vin_d_Dex_Din_kin' ; model = mati.EXCHANGE(structure, acqPulse) ;
end

%% Create an image data object
% The image noise sigma could be a scalar (i.e., uniform noise across the whole image) or a matrix with the same size of the image volume. If you are unclear about the noise, choose an empty for the noise sigma. 
noiseSigma = [] ; 
% Create an image data object
acqData = mati.ImageData(double(acqImg), noiseSigma, mask) ; 

%% Create a data fitting object
% There are two options
% # Default. You can simply use the default fitting options for your data. 
% # Special requirement. You can specify some fitting options to overwrite default fitting options. This provides with flexibility to control your fitting process. 
% 
flag.useDefaultFitopts = 'n' ; 
if flag.useDefaultFitopts == 'y'
    fitPars = mati.FitPars(model) ; 
else
    % specify some fitting options
    fitopts.dictionary.ds = [0.2:0.2:30] ; % fitting range of cell size $d$ is from 0.2 to 30 μm with a step size of 0.2 μm. 
    fitopts.priorDist.pd.ds =  normpdf(fitopts.dictionary.ds,15,300) ;  % When you specify a new dictionary.ds (cell size range), you need to update prior distribution probabiliy density of ds
    % fitopts.priorDist.distName = 'none' ; 
    fitopts.flag.deivim = 'n' ;         % Don't remove IVIM effects if the perfusion component is small. 
    fitopts.flag.getADC = 'y' ; 

    % create a FitPars object
    fitPars = mati.FitPars(model, fitopts) ; 
end

%% Fit model to data
% You have done all the preparation. The actual fitting code is very simple. 
[fitOut, fitPars] = fitPars.Fit(acqData) ; 

%% Check the fitting outcomes. 
% There are three categories of outcomes in the fitOut
% # IMPULSED fitted parameters:vin, d, and Dex
% # IMPULSED derived parameters using vin and d: rho (3D cell density), cellularity (2D), and cellularity_index (vin/d)
% # time-dependent ADC: ADC1, ADC2, and ADC3. Their corresponding diffusion times are in fitOut.tidiff

fitOut

%% Save results
% All fitted results, processed signals, and fitting options will be save in a *.mat file
% Morever, all parametric maps will be save as NIfTI files
fprintf('\n-----------------------------------------------------------------------------------------------------------\n\t Data fitting done. Saving Results to NIfTI images ...\n ----------------------------------------------------------------------------------------------------------\n')

% Check result folder
if ~isfolder(dirResults),    mkdir(dirResults) ; end

% save all results to a MATLAB .mat file
save(fullfile(dirResults, 'Results_IMPULSED.mat')) 

% Output parametric maps in the Nifti format
mati.Tools.OutputMapsNIfTI(fitOut, Data_nii, dirResults) ; 

%% [Optional] Check fitted results
% check fitted parametric map and VOI-based histogram of fitted d
mati.Tools.CheckMicrostructuralDMRIMap(fitOut, 'd') ; 

% check fitted parametric map and VOI-based histogram of fitted ADC1
mati.Tools.CheckMicrostructuralDMRIMap(fitOut, 'cellularity') ; 


%% [optional] Check fitting quality
% Voxel-wise data fitting quality can be checked on  any single slice containing VOI. This is an interactive GUI so that users can manual pick any voxel inside VOI to check the fitting quality. 

% Choose a slice that contains VOI
nSlice = 12 ; 
% Check fitting quality
mati.Tools.CheckDiffusionFits(fitPars.model, acqData, fitOut, nSlice, 1)

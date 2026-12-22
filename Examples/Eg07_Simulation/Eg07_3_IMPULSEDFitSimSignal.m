%% This script shows how to write a script to simulate dMRI signals using the MATI simulation code
% As a demonstration and also a validation, simulations will be performed in 1D (parallel plane), 2D (cylinder), and 3D (sphere) simple geometries in this script. 
% The simulated dMRI signals are then compared with the theoretical predictions using the analytical equations
% This is a recommended means to validate the accuracy of any future dMRI simualtions with structures
% 
% Users can modify:
% 1. nMethod: The pulse sequences that are used to measure dMRI signals. Some previously-published dMRI sequences are shown  below, but users can make combinations of dMRI pulse sequences that are supported by the MATI. 
% 2. Ndim: The dimension of the tissue structure. Some pre-defined free water tissue files are stored in the 'tissues' folder. Users can define any files based on their needs. 
%           1. plane_20_01_01.dat is 1D restricted diffusion between two parallel planes. NOTE: the x axis is along array rows (i.e., vertical) so that the diffusion gradient must be along the x axis. 
%           2. cylinder_11_11_01.dat is 2D restricted diffusion inside an impermeable cylinder. NOTE: the y axis is along array columns (i.e., horizontal) so that the diffusion gradient can be any direction in the x-y plane
%           3. sphere_10_10_10.dat is 3D restricted diffusion inside an impermeable sphere. NOTE: the z axis is along array slices and the diffusion gradient can be in any direction. 
% 
% -------------------------------------------------------------------------------------------------------------------------
% Author: Junzhong Xu, Dec 24, 2022
%  If you have any questions for comments, please contact Junzhong (JZ) Xu (junzhong.xu@vanderbilt.edu)
% 
% -------------------------------------------------------------------------------------------------------------------------
% 

%% Preliminaries
clear variables ; 
clc ; 
flag.useGPU = 'y' ; flag.verbose = 'n' ; 
flag.dir.tissue = fullfile('.','TissueGenerator','tissues') ; flag.dir.result = fullfile('.','Results') ; 
if ~isfolder(flag.dir.result), mkdir(flag.dir.result) ; end
warning off ; 

%% ----------------- define microstructural file and parameters ----------
nStructureType = 3 ; 

switch nStructureType
    case 1  % 1D
        structureFit.geometry = 'plane' ; structureFit.modelName = '1compt' ; 
        load(fullfile(flag.dir.tissue, '1DBounded_50_01_01.mat'),'structure') ;  structure.Pm = 0 ;   structure.c = 1 ; structure.BC = 'bounded' ; 
    case 2  % 2D
        structureFit.geometry = 'cylinder' ; structureFit.modelName = 'impulsed_vin_d_Dex' ; structureFit.Din = 2 ; structureFit.betaex = 0 ; 
%         load(fullfile(flag.dir.tissue, '2DDemyelinatedAxon_SquarePacking_22_22_01.mat'),'structure') ;  
        load(fullfile(flag.dir.tissue, '2DDemyelinatedAxon_HexagonalPacking_22_38_01.mat'),'structure') ;  
        structure.Pm = 0 ;   structure.c = [1, 1] ; structure.BC = 'rpbc' ; 
    case 3  % 3D
        % filename = '3DHomogenousCell_SCPacking_21_21_21' ; 
        % filename = '3DHomogenousCell_BCCPacking_25_25_25' ; 
        filename = '3DHomogenousCell_FCCPacking_30_30_30' ; 
        structureFit.geometry = 'sphere' ; structureFit.modelName = 'IMPULSED_vin_d_Dex_Din' ; structureFit.betaex = 0 ; 
        load(fullfile(flag.dir.tissue, sprintf('%s.mat',filename)),'structure') ;  
        structure.Pm = 0 ;   structure.c = [1, 1] ; structure.BC = 'rpbc' ; 
    otherwise
        error('Ndim is the dimension that should be 1, 2, or 3')
end

% factor=12 ; 
% structure.dr=structure.dr*factor ; 
% structure.property.d = structure.property.d * factor ; 


%% ---------------- define pulse sequence parameters -------------
% AcqProtocol= 'ADC_Spectrum', 'IMPULSED_Animal', 'IMPULSED_Human_65mT/m', 'IMPULSED_Human_45mT/m', 'VERDICT', 'SSIFT'
acqProtocol = 'IMPULSED_human_65mtm' ; 
acqPulses= mati.Physics.PresetPulse(acqProtocol) ; 


%% ----------------------- Simulation----------------------------
tic
disp('----------- start simulation -----------') 
[signal, comptSignals] = mati.Simulator.RunSim(structure, acqPulses, flag) ; 
s0 = mean(signal(acqPulses.b==0)) ; 
toc

sigma_noise = eps ; 
% Create an ImageData object for MATI
[Npulse, Nparms] = size(signal/s0) ; 
data = mati.ImageData(reshape(signal'/s0,[Nparms, 1, 1, Npulse]), sigma_noise) ; 


%% ---------------------- Fit IMPULSED model to simulated data -----------------------------
% Create an IMPULSED model object
impulsed = mati.IMPULSED(structureFit, acqPulses) ; 

% Create a Fit object
fitopts.flag.deivim = 'n' ;             % no IVIM in the simulated data

% Create a data fitting object
fitpars = mati.FitPars(impulsed, fitopts) ; 

% Fit model to data
fitout = fitpars.Fit(data) ; 

%% save results
fileResult = fullfile(flag.dir.result,sprintf('Results_%s_%s', acqProtocol, filename)) ; 
if isfile(fileResult)
    answer = questdlg('Do you want to overwrite Result file?', ...
        'Result file exists', ...
        'Yes', 'No') ; 
    switch lower(answer)
        case 'yes'
            save(fileResult)
        case 'no'
    end
else
    save(fileResult)
end

%% visualization
mati.Tools.SetPlotPars() ; 
figure(1) ; clf ; set(gcf, 'Units', 'inches', 'Position', [12 10 3.4 3]) ; 
signalNorm = signal/signal(1) ; % normalize signal
% show simulated signals
mati.Tools.ShowDiffusionSignal(acqPulses, signalNorm, 'marker')
hold on
% show fitted signals
mati.Tools.ShowDiffusionSignal(acqPulses, impulsed.FcnSignal({fitout.vin, fitout.d, fitout.Dex, fitout.Din}, impulsed),'line')
% Compare fitted results to the ground truth value 
title(sprintf('true d=%.2fμm, fitted d=%.2fμm', structure.property.d, fitout.d))
ylim([0.4 1.05]) ; 
grid on ; box on ; 

%% end
disp('---------------End of running-----------------') ; 


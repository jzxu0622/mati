%% This script shows how to write a script to simulate dMRI signals using the MATI simulation code
% As a demonstration and also a validation, simulations will be performed in 1D, 2D, and 3D free unrestricted water in this script. 
% By setting structure.D = structure.Dfree, the simulated ADC must be equal to structure.Dfree. 
% This is to validate the accuracy of simulations
% 
% Users can modify:
% 1. acqProtocol: The pulse sequences that are used to measure dMRI signals. Some previously-published dMRI sequences can be loaded from mati.Physics.PreDefinedPulses(), but users can make combinations of dMRI pulse sequences that are supported by the MATI. 
% 2. nStructure: The number of structure from a list of pre-defined structure files. Please refer to TissueGenerator to make structures for MATI package
% 
% -------------------------------------------------------------------------------------------------------------------------
% Author: Junzhong Xu, Dec 24, 2022
%  If you have any questions for comments, please contact Junzhong (JZ) Xu (junzhong.xu@vanderbilt.edu)
% 
% -------------------------------------------------------------------------------------------------------------------------
% 

%% Preliminaries
clearvars ; 
clc ; 
flag.useGPU = 'n' ; flag.verbose = 'n' ; 
flag.dir.tissue = fullfile('.','TissueGenerator','tissues') ; flag.dir.result = fullfile('.','Results') ; 
if ~isfolder(flag.dir.result), mkdir(flag.dir.result) ; end
warning off ; 

%% load structure file
filenames = ["1DFree_50_01_01.mat", "2DFree_20_20_01.mat", "3DFree_50_50_50.mat"] ; 

nStructure = 1 ; 
load(fullfile(flag.dir.tissue,filenames(nStructure)), 'structure')


%% ------------ modif the following parameters as needed ------------
% structure.Ntype = 1 ;          % # of diffusion compartment types
% structure.Dfree = 3 ;           % [μm^2/ms], diffusion coefficient of free water. = 3.07 μm^2/ms at 37.5ºC, = 2.02 μm^2/ms at 20ºC 
% structure.cfree = 1 ;            % free water concentration = 1 [a.u.]
% 
% structure.D = structure.Dfree ;         % [μm^2/ms], diffusion coefficient 
% structure.c = structure.cfree ;            % free water concentration = 1 [a.u.]
% structure.scheme = 'exp' ;      % discretization scheme
% structure.flag.useT2 = 'n' ;      % consider T2 relaxation? 
% structure.BC = 'rpbc' ;      % Boundary condition: 'rpbc (revised periodic boundary condition)' or 'bounded'  at boundaries. Free water must be rpbc


%% ---------------- define pulse sequence parameters -------------
acqProtocol = 'ADC_Spectrum' ; %, 'IMPULSED_Animal', 'IMPULSED_Human', 'VERDICT', 'SSIFT'
% acqProtocol = 'IMPULSED_Animal' ; 
acqPulses = mati.Physics.PresetPulse(acqProtocol) ; 


%% ----------------------- Simulation----------------------------
disp('----------- start simulation -----------') 
[signal,comptSignals] = mati.Simulator.RunSim(structure, acqPulses, flag) ; 

%% save results
fileResult = fullfile(flag.dir.result,sprintf('Results_%s_%s', acqProtocol, filenames(nStructure))) ; 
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

%% Comparison of simulated vs analytical
mati.Tools.SetPlotPars() ; 
figure(1) ; clf ; set(gcf, 'Units', 'inches', 'Position', [12 10 3.4 3]) ; 
ADC = -log(signal/mean(signal(acqPulses.b==0)))./acqPulses.b ; 
hold on 
plot(acqPulses.tdiff, ones(size(acqPulses.tdiff))*structure.Dfree,'r', LW, 2)
plot(acqPulses.tdiff(acqPulses.n~=0), ADC(acqPulses.n~=0), 'bo', LW,1, MFC,'g') ; 
plot(acqPulses.tdiff(acqPulses.n==0), ADC(acqPulses.n==0), 'bs', LW,1, MFC,'b') ; 
if strcmpi(acqProtocol,'ADC_Spectrum')
    set(gca,'xscale','log')
end

set(gca,'ylim', [2 3.5]) ; 
ylabel('Simulated ADC [\mum^2/ms]', FS, 12)
xlabel('tdiff [ms]',FS, 12)
grid on ; box on 
legend('truth','simulated OGSE','simulated PGSE', FS,12, 'location','southeast')

%% end
disp('---------------End of running-----------------') ; 


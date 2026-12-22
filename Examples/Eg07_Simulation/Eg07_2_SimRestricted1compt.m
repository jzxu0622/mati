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
flag.useGPU = 'n' ; flag.verbose = 'n' ; 
flag.dir.tissue = fullfile('.','TissueGenerator','tissues') ; flag.dir.result = fullfile('.','Results') ; 
if ~isfolder(flag.dir.result), mkdir(flag.dir.result) ; end
warning off ; 

%% ----------------- define microstructural file and parameters ----------
nStructureType = 2 ; 

switch nStructureType
    case 1  % 1D
        structureAna.geometry = 'plane' ; 
        load(fullfile(flag.dir.tissue, '1DBounded_50_01_01.mat'),'structure') ;  structure.Pm = 0 ;   structure.c = 1 ; structure.BC = 'bounded' ; 
    case 2  % 2D
        structureAna.geometry = 'cylinder' ; 
        % filename = '2DDemyelinatedAxon_SquarePacking_22_22_01' ; 
        filename = '2DDemyelinatedAxon_HexagonalPacking_22_38_01' ; 
        load(fullfile(flag.dir.tissue, sprintf('%s.mat',filename)),'structure') ;  
        structure.Pm = 0 ;   structure.c = [0, 1] ; structure.BC = 'rpbc' ; 
    case 3  % 3D
        structureAna.geometry = 'sphere' ; 
        % filename = '3DHomogenousCell_SCPacking_21_21_21' ; 
        % filename = '3DHomogenousCell_BCCPacking_25_25_25' ; 
        filename = '3DHomogenousCell_FCCPacking_30_30_30' ; 
        load(fullfile(flag.dir.tissue, sprintf('%s.mat',filename)),'structure') ;  
        structure.Pm = 0 ;   structure.c = [0, 1] ; structure.BC = 'rpbc' ; 
    otherwise
        error('Ndim is the dimension that should be 1, 2, or 3')
end

factor=2 ; 
structure.dr=structure.dr*factor ; 
structure.property.d = structure.property.d * factor ; 


%% ---------------- define pulse sequence parameters -------------
% acqProtocol = 'ADCSpectrum', 'IMPULSED_Animal', 'IMPULSED_Human', 'VERDICT'
acqProtocol = 'IMPULSED_Animal' ; 
acqPulses= mati.Physics.PresetPulse(acqProtocol) ; 


%% ------------------------ Analytical results ------------------------
structureAna.modelName = 'dMRI_1compt_d_Din' ; 
diffModel = mati.dMRI(structureAna, acqPulses) ; 

% Calculate theoretical restricted dMRI signals based on analytical equations
signalAna = diffModel.FcnSignal({structure.property.d, structure.property.Din}, diffModel) ; 


%% ----------------------- Simulation----------------------------
disp('----------- start simulation -----------') 
[signal, comptSignals] = mati.Simulator.RunSim(structure, acqPulses, flag) ; 
s0 = mean(signal(acqPulses.b==0)) ; 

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


%% Comparison of simulated vs analytical
mati.Tools.SetPlotPars() ; 
figure(1) ; clf ; set(gcf, 'Units', 'inches', 'Position', [12 10 3.4 3]) ; 
hold on
plot([0 1],[0 1],'r', LW, 2)
plot(signalAna(acqPulses.n~=0), signal(acqPulses.n~=0)/s0, 'bo', MFC,'g' )
plot(signalAna(acqPulses.n==0), signal(acqPulses.n==0)/s0, 'ko', MFC,'y' )
ylim([min(signalAna), 1]) ; xlim([min(signal)/s0, 1]) ; 

ylabel('Simulated Signal [a.u.]', FS, 12)
xlabel('Analytical Signal [a.u.]',FS, 12)
legend('truth','simulated OGSE','simulated PGSE', FS,12, 'location','southeast')
grid on ; box on

figure(2) ; clf ; set(gcf, 'Units', 'inches', 'Position', [12 10 3.4 3]) ; 
hold on ; 
for n=0:max(acqPulses.n(:))
    ind = acqPulses.n==n ; 
    hln(n+1) = plot(acqPulses.b(ind), signalAna(ind), fig_color{n+1}) ; 
    plot(acqPulses.b(ind), signal(ind)/s0, fig_marker{n+1}) ; 
end
xlabel('b [μm^2/ms]', FS, 12)
ylabel('Signal [a.u.]') ; 
legend(hln,{'PGSE','OGSE(n=1)','OGSE(n=2)','OGSE(n=3)'}, 'Location','Southwest', FS,12)


%% end
disp('---------------End of running-----------------') ; 


%% Example of performing JOINT model (IMPULSED + transcytolemmal water exchange)
% This example shows how to simultaneously fit mean cell size $\bar{d}$ and intracellular water
% lifetime % $\tau_{in}$ based on simulated data. 
% 
% This script calls mati.JOINT and sample simulated data in the folder 'Data/simulation'
%
% *Reference* 
% 
% The main reference that should be cited when using the code in this script is
% 
% # JIang J, et al. Improving MR cell size imaging by inclusion of transcytolemmal water exchange. NMR Biomed  2022 Dec;35(12):e4799. doi: 10.1002/nbm.4799.
% 
% *Comments or questions?* 
% 
% Please send your comments or questions to Xiaoyu Jiang (xiaoyu.jiang@vumc.org) or Junzhong (JZ) Xu (junzhong.xu@vanderbilt.edu)


%% Preliminary 
clear variables
 
% Choose ground-truth parameters of interest
noiseSigma = 0.001 ;               % set SNR level (0: no noise)
Din = 1 ;               % intracellular diffusivity
diameter = 10 ;     % cell size diameter, ranging from 10 to 20 um
tau = 50 ;              % intracellular water lifetime, ranging from 50 ms to inf
Pm = 1/(tau*6/diameter-diameter/10/Din) ;       % calculate membrane permeability based on tau and diameter 
 

%% Load simulated signal and pulse sequence
load(fullfile('SampleData','Eg04_JOINT_simulation_data.mat'))

%% Prepare model and ImageData objects
% Select a specific JOINT model
structure.modelName = 'JOINT_vin_d_Dex_Din_kin' ; % set the fitting model
structure.geometry = 'sphere' ; 

% Create a JOINT object
joint = mati.JOINT(structure, acqPulse) ; 

% Create an ImageData object 
signal = mati.Physics.AddRicianNoise(signal, noiseSigma) ; 
acqData = mati.ImageData(reshape(signal,[1 1 1 length(signal)]), noiseSigma) ; 

%% Fit dMRI signals using a JOINT model
% Create a FitPars object
fitopts.solverName = 'fmincon';         % {'lsqcurvefit' , 'lsqnonlin' , 'fmincon'}
fitopts.options = optimoptions(fitopts.solverName,'Display','off') ;
fitopts.noiseModel = 'none' ; %{'none','standard';'logLikelihood'}
fitopts.flag.multistart = 'y' ; fitopts.flag.parfor = 'y' ; fitopts.flag.deivim = 'n' ; 
fitopts.NumStarts = 5 ; 
fitpars = mati.FitPars(joint, fitopts) ; 

% Fit the model to data
fitout = fitpars.Fit(acqData) ; 


%% Display the fitting results
tdiff=unique(joint.pulse.tdiff);
nf=length(tdiff);
color='rgbkmcy';
figure(1);
signal_fit = joint.FcnSignal({fitout.vin, fitout.d, fitout.Dex, fitout.Din, fitout.kin}, joint) ;
for i=1:nf
    index=find(joint.pulse.tdiff==tdiff(i));
    plot(joint.pulse.b(index),signal(index),[color(i) 'o'],'linewidth',1.5,'DisplayName',['raw signal, tdiff = ' num2str(tdiff(i)) ' ms']);
    hold on;plot(joint.pulse.b(index),signal_fit(index),[color(i) '--'],'linewidth',1.5,'DisplayName','fit using the Joint model');
end
% title(sprintf('d=%0.2f \\mum,v_i_n=%0.2f,\n D_i_n=%0.2f (\\mum^2/ms),\n D_e_x=%0.2f (\\mum^2/ms),\n \\tau_i=%0.2f ms',fitout.d,fitout.vin,fitout.Din,fitout.Dex,1/fitout.kin));
title(sprintf('d=%0.2f \\mum,v_i_n=%0.2f,D_i_n=%0.2f (\\mum^2/ms),\n D_e_x=%0.2f (\\mum^2/ms),\\tau_i=%0.2f ms',fitout.d,fitout.vin,fitout.Din,fitout.Dex,1/fitout.kin));
set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength', [.02 .02],'LineWidth', 1);
set(gca,'FontName','Aria','FontSize',10);pbaspect([1 1 1]);
set(gca, 'YScale', 'log');
legend('location','EastOutside');
xlabel('b-value (ms/\mum^2)');
ylabel('Normalized signal')
hold off;






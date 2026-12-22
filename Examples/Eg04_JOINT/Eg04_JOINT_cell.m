%% Example of performing JOINT model (IMPULSED + transcytolemmal water exchange)
% This example shows how to simultaneously fit mean cell size $\bar{d}$ and intracellular water
% lifetime % $\tau_{in}$ based on cultured cell data in vitro. 
% 
% This script calls mati.JOINT and sample cultured cell data in vitro in the folder 'Data/cell'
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

%% Load simulated signal and pulse sequence
load(fullfile('SampleData','Eg04_JOINT_MEL_cell_data.mat'))

% Select a specific JOINT model
structure.modelName = 'JOINT_vin_d_Dex_Din_kin' ; % set the fitting model
structure.geometry = 'sphere';
joint = mati.JOINT(structure, acqPulse) ;

% Create an ImageData object 
acqData = mati.ImageData(reshape(signal,[1 1 1 length(signal)])) ; 


%% Fit dMRI signals using a JOINT model
% Create a FitPars object
fitopts.fittingMethod = 'normal' ; 
fitopts.solverName = 'fmincon'; % {'lsqcurvefit' , 'lsqnonlin' , 'fmincon'}
fitopts.options = optimoptions(fitopts.solverName,'Display','off') ;
fitopts.noiseModel = 'none' ;
fitopts.flag.multistart = 'y' ; fitopts.flag.parfor = 'y' ; fitopts.flag.deivim = 'n' ; 
fitopts.NumStarts = 5 ; 
fitpars = mati.FitPars(joint, fitopts) ; 

% Fit the model to data
fitout = fitpars.Fit(acqData) ; 


%% Display the fitting results
tdiff = unique(joint.pulse.tdiff) ; 
nf = length(tdiff) ; 
color = 'rgbkmcy' ; 

figure(1);
signal_fit = joint.FcnSignal({fitout.vin, fitout.d, fitout.Dex, fitout.Din, fitout.kin}, joint) ;
for i=1:nf
    index=find(joint.pulse.tdiff==tdiff(i));
    plot(joint.pulse.b(index),signal(index),[color(i) 'o'],'linewidth',1.5,'DisplayName',['raw signal, tdiff = ' num2str(tdiff(i)) ' ms']);
    hold on;plot(joint.pulse.b(index),signal_fit(index),[color(i) '--'],'linewidth',1.5,'DisplayName','fit using the Joint model');
end
title(sprintf('d=%0.2f μm, v_i_n=%0.2f, D_i_n=%0.2f (μm^2/ms),\n D_e_x=%0.2f (μm^2/ms),\\tau_i=%0.2f ms',fitout.d,fitout.vin,fitout.Din,fitout.Dex,1/fitout.kin));
set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength', [.02 .02],'LineWidth', 1);
set(gca,'FontName','Aria','FontSize',10);pbaspect([1 1 1]);
set(gca, 'YScale', 'log');
legend('location','EastOutside');
xlabel('b-value (ms/μm^2)');
ylabel('Normalized signal')
hold off;






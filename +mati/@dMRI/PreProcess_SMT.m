function [fitParsNew, dataNew, fitOut] = PreProcess_SMT(fitPars, data)
%% mati.dMRI.PreProcess_SMT to pre-process diffusion weighted MRI data for SMT analysis
% INPUTS:
%       fitPars: a mati.FitPars object
%       data: a mati.ImageData object
% OUTPUTS:
%       out: a mati.ImageData object
%       fitOut: a structure that contains fitted outputs. 
% -------------------------------------------------------------------------------------------------------------------------
% Author: Junzhong Xu
%
% -------------------------------------------------------------------------------------------------------------------------

    %% preliminary
    % utlize the general PreProcess DWI 
    [fitPars, dataNew, fitOut] = mati.dMRI.PreProcess_DWI(fitPars, data) ; 

    %% Prepare SMT pulse
    pulse = fitPars.model.pulse ; 
    % check b shells
    bs = unique(pulse.b) ; bs = sort(bs, 'ascend') ; Nb = length(bs) ; 
    if Nb<2
        error('%s: SMT requires at least two b shells', mfilename) ; 
    else
        for nb=1:Nb
            pulseTemp = pulse(pulse.b==bs(nb)) ; 
            if length(unique(pulseTemp.shape))>2
                error('%s: the b=%f shell has %d different gradient waveforms or diffusion times ', mfilename, bs(nb), length(unique(pulseTemp.shape))) ; 
            end
            if nb==1
                pulseNew = pulseTemp(1) ; 
            else
                pulseNew = cat(pulseNew, pulseTemp(1)) ; 
            end
        end
    end
    % New model with the new pulse
    modelNew = mati.dMRI(fitPars.model.structure, pulseNew) ;
    % New fitPars with the new model and new pulse
    fitParsNew = mati.FitPars(modelNew, fitPars.fitopts) ; 

    %% Spherical mean of data
    Img = zeros(data.Nx, data.Ny, data.Nz, Nb) ; 
    for nb = 1:Nb
        Img(:,:,:,nb) = mean(data.img(:,:,:,pulse.b==bs(nb)),4) ; 
    end
    % create a new mati.ImageData object with the spherical mean data 
    dataNew = mati.ImageData(double(Img), data.sigma, data.mask) ; 

end


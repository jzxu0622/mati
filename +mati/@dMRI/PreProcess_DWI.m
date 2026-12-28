function [fitPars, dataNew, fitOut] = PreProcess_DWI(fitPars, data)
%% mati.dMRI.PreProcessDWI to either normalize or remove IVIM effects in diffusion weighted MRI data
% If fitopts.flag.getADC == 'y', ADC(tdiff) will be calculated as well. 
% See mati.dMRI.NormalizeSignal for all options. 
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
    warning('off') ; 
    
    % check input 
    if ~isa(data,'mati.ImageData'), error('%s: the input data should be an ImageData object',mfilename) ; end
    
    % preparation 
    Img = data.img ; 
    pulse = fitPars.model.pulse ; 
    fitOut = struct ; 
    
    %% check multiple diffusion times tdiff
    tdiffs = unique(pulse.tdiff) ; tdiffs = sort(tdiffs, 'descend') ; 
    % temporary Img reshaped for computing convenience
    tmpImgAll = reshape(Img, [data.Nx*data.Ny*data.Nz, data.Nt]) ; 
    % initialization of fitout of ADC 
    if any(strcmpi(fitPars.fitopts.flag.getADC, {'y','yes'}))
        fitOut.tdiff = tdiffs ; 
    end
    % ----------------------------- Normalization or deivim -----------------------------
    % the model signals, e.g., the dictionary, are processed in the same way in mati.FitPars
    [tmpImg, tmpS0] = mati.dMRI.NormalizeSignal(tmpImgAll(data.mask(:), :), pulse, fitPars.fitopts) ; 
    tmpImgAll(data.mask(:), :) = tmpImg ; 
    % voxels outside the mask are scaled by the mean S(b=0) inside the mask
    for ntdiff = 1:size(tmpS0,2)
        ind_tdiff = (pulse.tdiff==tdiffs(ntdiff)) ; 
        tmpImgAll(~data.mask(:), ind_tdiff) = tmpImgAll(~data.mask(:), ind_tdiff) ./ mean(tmpS0(:,ntdiff),'omitnan') ;  
    end

    % reshape image 
    Img = reshape(tmpImgAll, [data.Nx, data.Ny, data.Nz, data.Nt]) ; 
    % remove nan if any
    Img(isnan(Img)) = 0 ; 

    %% update image object
    dataNew = data.UpdateImg(Img) ; 
    
end  % end of function

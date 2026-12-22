function [fitPars, dataNew, fitOut] = PreProcess_DWI(fitPars, data)
%% mati.dMRI.PreProcessDWI to either normalize or remove IVIM effects in diffusion weighted MRI data
% If fitopts.flag.getADC == 'y', ADC(tdiff) will be calculated as well. 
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
    tdiffs = unique(pulse.tdiff) ; tdiffs = sort(tdiffs, 'descend') ; Ntdiff = length(tdiffs) ; 
    % temporary Img reshaped for computing convenience
    tmpImgAll = reshape(Img, [data.Nx*data.Ny*data.Nz, data.Nt]) ; 
    % initialization of fitout of ADC 
    if any(strcmpi(fitPars.fitopts.flag.getADC, {'y','yes'}))
        fitOut.tdiff = tdiffs ; 
    end
    % ----------------------------- Normalization or deivim -----------------------------
    if any(strcmpi(fitPars.fitopts.flag.deivim, {'y','yes'})) || any(strcmpi(fitPars.fitopts.flag.normalization, {'y','yes'}))
        for ntdiff = 1:Ntdiff
            ind_tdiff = (pulse.tdiff==tdiffs(ntdiff)) ; 
            ind_diffusion = ind_tdiff & ((pulse.b >= fitPars.fitopts.ADCfit_bmin) & (pulse.b <= fitPars.fitopts.ADCfit_bmax)) ; 
            ind_IVIM = ind_tdiff & (pulse.b < fitPars.fitopts.ADCfit_bmin)  ; 
            ind_norm = ind_tdiff & ((pulse.b > 0) & (pulse.b < fitPars.fitopts.ADCfit_bmax)) ; % for normalization: all b > 0 & ADC fitting
            ind_b0 = ind_tdiff & (pulse.b<fitPars.fitopts.S0_bmax) ;       % indices of all b=0 of the nth tdiff 

            % ------------ Remove IVIM ---------------
            if any(strcmpi(fitPars.fitopts.flag.deivim, {'y','yes'}))
                if sum(ind_diffusion) < 2  % not enough points to perform ADC fitting so IVIM is not removed
                    warning on ; warning('%s: Not sufficient points for diffusion fitting to remove IVIM with tdiff=%.2f ms. Include all low b values as well. ',mfilename, tdiffs(ntdiff)) ; warning off ; 
                    ind_fit = ind_IVIM | ind_diffusion ; 
                else
                    ind_fit = ind_diffusion ; 
                end
                % fit the function -log(signal) ~ b*ADC - log(S0) 
                tmpImg = tmpImgAll(data.mask, ind_fit) ; 
                % mono-exponential fit
                [tmpP] =arrayfun(@(n) polyfit(pulse.b(ind_fit), -log(tmpImg(n,:)), 1), 1:size(tmpImg,1), 'UniformOutput', false) ; 
                tmpADC = cellfun(@(x) x(1), tmpP) ;     tmpS0 = cellfun(@(x) exp(-x(2)), tmpP) ; 
                % scale all signals in the IVIM region including b=0
                tmpImgAll(data.mask(:), ind_IVIM) = tmpS0' .* exp(-pulse.b(ind_IVIM)*tmpADC)' ; 
                % -------------- normalization --------------
                if any(strcmpi(fitPars.fitopts.flag.normalization, {'y','yes'}))
                    % scale all signals of this tdiff
                    tmpImgAll(data.mask(:), ind_tdiff) = tmpImgAll(data.mask(:), ind_tdiff) ./ tmpS0(:) ; 
                    tmpImgAll(~data.mask(:), ind_tdiff) = tmpImgAll(~data.mask(:), ind_tdiff) ./ mean(tmpS0(:)) ;  
                end
            % -------------- Do not remove IVIM --------------------
            else
                if any(strcmpi(fitPars.fitopts.flag.normalization, {'y','yes'}))
                    % fit S0 from the function -log(signal) ~ b*ADC - log(S0) for all 0 < b < ADCfit_bmax in the IVIM + diffusion regions
                    tmpImg = tmpImgAll(data.mask, ind_norm) ; 
                    % mono-exponential fit
                    [tmpP] =arrayfun(@(n) polyfit(pulse.b(ind_norm), -log(tmpImg(n,:)), 1), [1:size(tmpImg,1)], 'UniformOutput', false) ; 
                    tmpADC = cellfun(@(x) x(1), tmpP) ;     tmpS0 = cellfun(@(x) exp(-x(2)), tmpP) ; 
                    
                    % scale all tmpImgAll voxels first
                    tmpImgAll(data.mask(:), ind_b0) = tmpS0(:) ; 
                    tmpImgAll(data.mask(:), ind_tdiff) = tmpImgAll(data.mask(:), ind_tdiff) ./ tmpS0(:) ; 
                    tmpImgAll(~data.mask(:), ind_tdiff) = tmpImgAll(~data.mask(:), ind_tdiff) ./ mean(tmpS0(:)) ;  
                end
            end     % deivim

        % outliers

        end     % ntdiff
    end     % deivim or normalization

    % reshape image 
    Img = reshape(tmpImgAll, [data.Nx, data.Ny, data.Nz, data.Nt]) ; 
    % remove nan if any
    Img(isnan(Img)) = 0 ; 

    %% update image object
    dataNew = data.UpdateImg(Img) ; 
    
end  % end of function

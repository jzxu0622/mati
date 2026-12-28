function [signal, S0] = NormalizeSignal(signal, pulse, fitopts, isModel)
%% mati.dMRI.NormalizeSignal to normalize diffusion signals and/or remove IVIM effects for each diffusion time
% The acquired data and the model signals (e.g., the dictionary) must be processed in the same way. Otherwise, the fitted parameters are biased.
% INPUTS:
%       signal: a N x Nacq matrix. N is the number of voxels or parameter sets
%       pulse: a mati.DiffusionPulseSequence object
%       fitopts: a structure with S0_bmax, ADCfit_bmin, ADCfit_bmax, flag.normalization, and flag.deivim
%       isModel: true for model signals and false (default) for acquired data
% OUTPUTS:
%       signal: a N x Nacq matrix with the processed signals
%       S0: a N x Ntdiff matrix with S(b=0) of each diffusion time in descending order. It is empty if signals are not normalized
% OPTIONS:
%       flag.deivim = 'n': signals are divided by the measured S(b=0) of the same diffusion time.
%                                   If a diffusion time has no b=0 image, S(b=0) is extrapolated from b>0 instead
%       flag.deivim = 'y': a mono-exponential fit to ADCfit_bmin <= b <= ADCfit_bmax replaces the signals with smaller b values, including b=0.
%                                   S(b=0) is from the same fit. Model signals are processed in the same way
%       flag.normalization = 'y' or 'n': divide signals by S(b=0) or not
%       flag.normalization = 'v1.1': reproduce MATI v1.1, i.e., S(b=0) is always extrapolated and the model signals are not processed
% -------------------------------------------------------------------------------------------------------------------------
% Author: Junzhong Xu
%
% -------------------------------------------------------------------------------------------------------------------------

    %% preliminary
    if nargin < 4, isModel = false ; end
    S0 = [] ; 
    if ~isa(pulse, 'mati.DiffusionPulseSequence'), return ; end          % not diffusion MRI
    isOn = @(name, values) isfield(fitopts.flag, name) && any(strcmpi(fitopts.flag.(name), values)) ; 
    isV11 = isOn('normalization', {'v1.1'}) ; 
    isNormalized = isOn('normalization', {'y','yes','v1.1'}) ; 
    isDeivim = isOn('deivim', {'y','yes'}) ; 
    if ~isNormalized && ~isDeivim, return ; end 
    if isModel && (isV11 || ~isOn('preProcess', {'y','yes'})), return ; end          % acquired data are not processed or only the data are processed (v1.1)

    %% process signals of each diffusion time
    b = pulse.b(:)' ; tdiff = pulse.tdiff(:)' ; 
    tdiffs = sort(unique(tdiff), 'descend') ; Ntdiff = length(tdiffs) ; 
    if isNormalized, S0 = ones([size(signal,1), Ntdiff], 'like', signal) ; end
    for ntdiff = 1:Ntdiff
        ind_tdiff = (tdiff == tdiffs(ntdiff)) ; 
        ind_b0 = ind_tdiff & (b < fitopts.S0_bmax) ;       % indices of all b=0 of the nth tdiff 

        if isDeivim         % ------------ Remove IVIM ---------------
            ind_low = ind_tdiff & (b < fitopts.ADCfit_bmin) ; 
            ind_fit = ind_tdiff & (b >= fitopts.ADCfit_bmin) & (b <= fitopts.ADCfit_bmax) ; 
            if sum(ind_fit) < 2     % not enough points to perform ADC fitting so IVIM is not removed
                showWarning(isModel, 'Not sufficient points for diffusion fitting to remove IVIM with tdiff=%.2f ms. Include all low b values as well.', tdiffs(ntdiff)) ; 
                ind_fit = ind_fit | ind_low ; 
            end
            if any(ind_fit) && all(b(ind_fit) < fitopts.S0_bmax)         % only b=0 is available for the fit, so the measured S(b=0) is used
                tmpS0 = mean(signal(:, ind_fit), 2) ; 
            else
                [tmpS0, tmpADC] = fitMonoExp(signal(:, ind_fit), b(ind_fit)) ; 
                % replace all signals in the IVIM region including b=0
                signal(:, ind_low) = tmpS0 .* exp(-tmpADC * b(ind_low)) ; 
            end
        elseif isV11 || ~any(ind_b0)    % ------------ S(b=0) is extrapolated from b>0 ---------------
            if ~isV11, showWarning(isModel, 'No b=0 image with tdiff=%.2f ms. S(b=0) is extrapolated from b>0 for both the data and the model.', tdiffs(ntdiff)) ; end
            ind_fit = ind_tdiff & (b > 0) & (b < fitopts.ADCfit_bmax) ; 
            tmpS0 = fitMonoExp(signal(:, ind_fit), b(ind_fit)) ; 
            signal(:, ind_b0) = repmat(tmpS0, [1, sum(ind_b0)]) ; 
        else                % ------------ measured S(b=0) ---------------
            tmpS0 = mean(signal(:, ind_b0), 2) ; 
        end

        % -------------- normalization --------------
        if isNormalized
            tmpS0(~(tmpS0 > 0)) = NaN ;         % S(b=0) must be positive
            signal(:, ind_tdiff) = signal(:, ind_tdiff) ./ tmpS0 ; 
            S0(:, ntdiff) = tmpS0 ; 
        end
    end

end  % end of function

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [S0, ADC] = fitMonoExp(signal, b)
%% fit the function log(signal) ~ log(S0) - b*ADC to all rows of signal at the same time
    if length(unique(b)) < 2, error('mati.dMRI.NormalizeSignal: At least two b values are needed to extrapolate S(b=0)') ; end
    signal(~(signal > 0)) = NaN ;       % a logarithm needs positive signals
    A = pinv([ones([length(b),1]), -b(:)])' ; 
    P = log(signal) * A ; 
    S0 = exp(P(:,1)) ; ADC = P(:,2) ; 
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function showWarning(isModel, message, tdiff)
%% show the warning once, i.e., for the acquired data only
    if ~isModel, warning on ; warning(['mati.dMRI.NormalizeSignal: ', message], tdiff) ; warning off ; end
end

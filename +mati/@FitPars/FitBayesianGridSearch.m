function out = FitBayesianGridSearch(out, data, fitpars)
%% mati.FitPars.FitBayesianGridSearch to perform data fitting using the dictionary-based Bayesian grid searching method
% INPUTS:
%       out: fitting output structuret
%       data: MATI ImageData object
%       fitpars: FitPars object
% OUTPUTS:
%       out: fitted result structure
% -------------------------------------------------------------------------------------------------------------------------
% Author: Junzhong Xu
%
% -------------------------------------------------------------------------------------------------------------------------
    
    %% preliminary
    numByte = 4 ; % number of bytes for each number single = 32 bits = 4 bytes
    Nvoxel = sum(data.mask(:)) ; 
    
    % reshape acquired signals  (# of experiments) * 1 * (# of  voxels) 
    signal = reshape(data.img(repmat(data.mask,[1,1,1,data.Nt])), [Nvoxel, data.Nt])' ; % (# of experiments) * 1 * (# of voxels)
    signal = reshape(signal,[data.Nt, 1, Nvoxel]) ; 
    % get sigma
    if isempty(data.sigma)
        warndlg(sprintf('MATI: %s: The data.sigma = []. Set data.sigma to 0.001 for the Bayesian data fitting', mfilename))
        noiseSigma = 0.001 ; 
    elseif isscalar(data.sigma)
        noiseSigma  = data.sigma ; 
    else
        noiseSigma = reshape(data.sigma(data.mask), [1, 1, Nvoxel]) ;         % 1 * 1 * (# of voxels)
    end

    % initialization
    ind = zeros([1, Nvoxel]) ; 
    signalDictionary = fitpars.fitopts.dictionary.signal ; 

    if any(strcmpi(fitpars.fitopts.flag.useGPU, {'y','yes'})) 
        if ~canUseGPU               % No usable GPU for MATLAB 
            errordlg('MATLAB found no available GPU''s. This could be (1) a GPU was not appropriately installed or (2) the system does not support GPU. For example,  MATLAB does not support GPU usage on Mac OS!')
        else
            if gpuDeviceCount("available") > 1 && fitpars.fitopts.flag.indGPU==1         % multiple GPUs for MATLAB
                warning('It seems you have more than one GPU and you will GPU#1. If this is not what you want, please set fitopts.flag.indGPU to the index of the GPU that you want to use.')
            end
            gpuDevice(fitpars.fitopts.flag.indGPU) ; 
        end
        signalDictionary = gpuArray(signalDictionary) ; 
        signal = gpuArray(signal) ; 
        ind = gpuArray(ind) ; 
        memInfo = gpuDevice ; 
        memAvailable = memInfo.AvailableMemory ; % Available GPU memory in bytes
        maxNumel = 2^31 - 1 ;       % MATLAB does not allow more elements than this in a single GPU array
    else
        tmp = mati.Tools.memoryInfo('byte') ;       % available memory in bytes
        memAvailable = tmp.memoryAvailable ; 
        maxNumel = Inf ; 
    end

    % memInfo = memory ; 
    if numel(signalDictionary)*size(signal,3)*numByte*10 < memAvailable && numel(signalDictionary)*size(signal,3) <= maxNumel        % available memory is sufficient for the whole dotProduct 
        loglikelihood = mati.Physics.LogLikelihood(signalDictionary', signal, noiseSigma) ; 
        % weighted by prior distribution
        loglikelihood = exp(loglikelihood) .* fitpars.fitopts.priorDist.pd.pd ; 
        % dictionary matching (similarity)
        [~, ind] = max(loglikelihood, [], 1) ; 
    else                    % available memory is not sufficient for the whole dotProduct. use segmented calculation instead. 
        % segmentation of the signal matrix 
        Nblock = max(1, floor(min(memAvailable /numByte /10, maxNumel) / numel(signalDictionary))) ; % at least one voxel in each block
        Nseg = floor(Nvoxel/Nblock) ; 
        for n=1:(Nseg+1)
            % dot products of n-th segmented voxels
            if n<(Nseg+1)
                indRange = ((n-1)*Nblock+1):(n*Nblock) ; 
            elseif Nseg*Nblock == Nvoxel
                continue ; 
            else
                indRange = (Nseg*Nblock+1):Nvoxel ; 
            end

            if isscalar(noiseSigma), sigmaSeg = noiseSigma ; else, sigmaSeg = noiseSigma(:,:,indRange) ; end
            loglikelihood = mati.Physics.LogLikelihood(signalDictionary', signal(:,:, indRange), sigmaSeg) ; 
            % weighted by prior distribution
            loglikelihood = exp(loglikelihood) .* fitpars.fitopts.priorDist.pd.pd ; 
            % dictionary matching (similarity)
            [~, ind(indRange)] = max(loglikelihood, [], 1) ; 
        end
    end

    if any(strcmpi(fitpars.fitopts.flag.useGPU, {'y','yes'}))
        ind = gather(ind) ; 
    end

    %% output fitting results
    for n=1:fitpars.model.NumParms
        out.(fitpars.model.parmsLabels(n))(data.mask) = fitpars.fitopts.dictionary.(fitpars.model.parmsLabels(n))(ind) ; 
    end    

end % End of FitDictionaryMatching 

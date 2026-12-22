function out = FitDictionaryMatching(out, data, fitpars)
%% mati.FitPars.FitDictionaryMatching to perform data fitting using the dictionary matching method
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

    % normalize dictionary signal for each acquisition
    signalDictionary = fitpars.fitopts.dictionary.signal ./ sqrt(sum(fitpars.fitopts.dictionary.signal.^2,2)) ; 
    % reshape and normalize acquired signal voxel-wisely
    signal = reshape(data.img(repmat(data.mask,[1,1,1,data.Nt])), [sum(data.mask(:)), data.Nt])' ; % (# of experiments) * (# of voxels)
    signal = signal ./ sqrt(sum(signal.^2,1)) ;          % signal normalization voxel-wisely

    % initialization
    Nvoxel = size(signal, 2) ; 
    ind = zeros([1, Nvoxel]) ; 

    %% fitting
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
    if size(signalDictionary,1)*size(signal,2)*numByte*4 < memAvailable && size(signalDictionary,1)*size(signal,2) <= maxNumel        % available memory is sufficient for the whole dotProduct 
        % dot products of all voxels
        dotProduct = signalDictionary  * signal ; 
        % weighted by prior distribution
        if ~any(strcmpi(fitpars.fitopts.priorDist.distName,{'none','uniform'}))
            dotProduct = dotProduct .* fitpars.fitopts.priorDist.pd.pd ; 
        end
        % dictionary matching (similarity)
        [~, ind] = max(dotProduct,[], 1) ; 
        clear dotProduct
    else                    % available memory is not sufficient for the whole dotProduct. use segmented calculation instead. 
        % segmentation of the signal matrix 
        Nblock = max(1, floor(min(memAvailable /numByte /4, maxNumel) / size(signalDictionary,1))) ; % a quarter of the available memory because weighting by prior needs extra copies
        Nseg = floor(Nvoxel/Nblock) ; 
        for n=1:(Nseg+1)
            % dot products of n-th segmented voxels
            if n<(Nseg+1)
                indRange = ((n-1)*Nblock+1):(n*Nblock) ; 
            elseif Nseg*Nblock == size(signal,2)
                continue ; 
            else
                indRange = (Nseg*Nblock+1):Nvoxel ; 
            end
            dotProduct = signalDictionary  * signal(:, indRange) ; 
            % weighted by prior distribution
            dotProduct = dotProduct .* fitpars.fitopts.priorDist.pd.pd ; 
            % dictionary matching (similarity)
            [~, ind(indRange)] = max(dotProduct,[], 1) ; 
            clear dotProduct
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

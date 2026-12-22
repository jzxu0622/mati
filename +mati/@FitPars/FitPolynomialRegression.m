function out = FitPolynomialRegression(out, data, fitpars) 
%% mati.FitPars.FitPolynomialRegression to perform data fitting using the polynomial regression machine learning method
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
    
    degree = 3 ; 
    % training samples. A large dictionary needs too much memory, so a random subset (always the same one) is used for training
    maxSample = 2e5 ; Nsample = size(fitpars.fitopts.dictionary.signal,1) ; indTrain = (1:Nsample)' ; 
    if Nsample > maxSample
        indTrain = randperm(RandStream('mt19937ar','Seed',0), Nsample, maxSample)' ; 
    end
    parms = zeros([length(indTrain), fitpars.model.NumParms], 'single') ; 
    for n=1:fitpars.model.NumParms
        parms(:,n) = fitpars.fitopts.dictionary.(fitpars.model.parmsLabels(n))(indTrain) ; 
    end
    % physics-informed MR training and fitting
    x_train = mati.FitPars.MomentsExtended(mati.Physics.AddRicianNoise(fitpars.fitopts.dictionary.signal(indTrain,:),data.sigma),degree);
    
    if any(strcmpi(fitpars.fitopts.flag.useGPU, {'y','yes'}))
        x_train = gpuArray(x_train) ; 
    end
    
    Pinv_X=pinv(x_train) ; 
    coeffs=Pinv_X*parms ; 
    
    % fitting
    signal = reshape(data.img(repmat(data.mask,[1,1,1,data.Nt])), [sum(data.mask(:)), data.Nt]) ; % (# of experiments) * (# of voxels)
    
    if any(strcmpi(fitpars.fitopts.flag.useGPU, {'y','yes'}))
        signal = gpuArray(signal) ; 
    end
    
    x_test = mati.FitPars.MomentsExtended(signal,degree);
    x_fit = x_test*coeffs;
    if any(strcmpi(fitpars.fitopts.flag.useGPU, {'y','yes'}))
        x_fit = gather(x_fit) ; 
    end
    for n=1:fitpars.model.NumParms
        out.(fitpars.model.parmsLabels(n))(data.mask) = x_fit(:,n) ; 
    end












end

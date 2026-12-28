function [out,this] = Fit(this, data)
%% mati.FitPars.Fit to fit any model to data
%
% -------------------------------------------------------------------------------------------------------------------------
% INPUTS:
%       this: a mati.FitPars object
%       data: a mati.ImageData object
% OUTPUTS:
%       out: a structure
%           .mapLabels: the name labels of output parametric map
%           .NumParms: number of fitting parameters
%           .{parm}: if fittingMethod=={'normal','general','dictionary'}, fitted parameter maps. # of maps vary based on this.model.parms_labels
%           . resnorm: map of squared 2-norm of the residual 
%           .exitflag: map of exitflag. false: fitting successful; true: fitting failed
%       this: a mati.FitPars object with updated info such as dictionary, priorDist
%       data: updated mati.ImageData object with normalized or ivim-corrected data 
% -------------------------------------------------------------------------------------------------------------------------

    %% preliminary
    warning('off') ; 
    % check input 
    if ~isa(this,'mati.FitPars') || ~isa(data,'mati.ImageData'), error('%s: The inputs should be an FitPars object and an ImageData object',mfilename) ; end

    %% preprocessing data
    % denoise always as the first step
    if any(strcmpi(this.fitopts.flag.denoise, {'y','yes'})) 
        % Also recommend to use MRtrix dwidenoise
        addpath(genpath(fullfile(mati.Tools.pathMATI,'External')))
        if data.Nz<=1
            warning('%s: The input data has only one slice i.e., Nz=1. Denoising disabled. ', mfilename) ; 
        else
            if data.Nz<5        % if image size < kernal size
                tmp.kernal = [min(5, data.Nx), min(5, data.Ny), data.Nz] ; 
                data = data.UpdateImg(MPdenoising(data.img,[],tmp.kernal)) ; 
            else
                data = data.UpdateImg(MPdenoising(data.img)) ; 
            end
        disp('------ denoising performed -----------') ; 
        end
    end
    % degibbs
    if any(strcmpi(this.fitopts.flag.degibbs, {'y','yes'}))
        % do nothing here. Recommend to use MRtrix degibbs to remove gibbs ringing. 
    end

    %% Pre processing to prepare data. For example, IVIM removal or signal normalization can be applied here. 
    if any(strcmpi(this.fitopts.flag.preProcess, {'y','yes'})) 
        [this, data, fitOut] = this.model.FcnPreProcess(this, data) ; 
    end

    % output normalized/corrected data and the options that were used
    out.data = data ; 
    out.fitopts = rmfield(this.fitopts, intersect(fieldnames(this.fitopts), {'dictionary','priorDist'})) ; 

    %% fitting preparation 
    % preparation of output parametric maps
     switch this.fitopts.fittingMethod
         case {'normal','general','dictionary_matching','polynomial_regression','bayesian_grid_search','nls','nlls','nllsq'}       % normal/general fitting methods, i.e., minimize ObjectiveFcn     
            map0 = zeros([data.Nx, data.Ny, data.Nz]) ; 
            out.mapLabels = this.model.parmsLabels ; 
            out.mapUnits = this.model.parmsUnits ; 
            % initialization 
            for n = 1:length(out.mapLabels) , out.(out.mapLabels(n)) = map0 ; end
            clear map0 ; 
         case 'special'                 % special fitting such as MRI-cytometry
            out.mapLabels = this.model.parmsLabels ; 
            out.mapUnits = this.model.parmsUnits ; 
            out.parms = cell([data.Nx, data.Ny, data.Nz]) ; 
        otherwise 
            error('%s: The fitopts.fittingMethod must be ''normal'' or ''special''',mfilename) ; 
     end
    
    %% fitting
    switch this.fitopts.fittingMethod           
        % Pixel-wise normal/general fitting methods, i.e., minimize ObjectiveFcn
        case {'normal','general','nls','nlls','nllsq','special'}       
            out = mati.FitPars.FitVoxelwise(out, data, this) ; 

        % non-pixel-wise dictionary-based fitting, including dictionary matching and Bayesian
        case {'dictionary_matching','polynomial_regression','bayesian_grid_search'}       
            % --------------------- generate dictionary ---------------------
            this.fitopts.dictionary = this.CreateDictionary(this.model) ; % (# of parameter combinations) * (# of experiments)
            % --------------------- generate prior distribution ---------------------
            this.fitopts.priorDist.pd.pd = this.CreatePriorDistribution(this.model) ; 
            % ---------------- dictionary fitting ---------------------
            switch this.fitopts.fittingMethod
                case {'dictionary_matching'}       % dictionary matching, requiring normalization in both the dictionary and signals
                    out = mati.FitPars.FitDictionaryMatching(out, data, this) ; 
                case {'polynomial_regression'}           % supervised machine learning regression
                    out = mati.FitPars.FitPolynomialRegression(out, data, this) ; 
                case {'bayesian_grid_search'}                       % simple bayesian_grid_search fitting 
                    out = mati.FitPars.FitBayesianGridSearch(out, data, this) ; 
            end     % End of solverName
    end     % End of fittingMethod


    %% ADC maps for diffusion MRI
    if  isa(this.model.pulse, 'mati.DiffusionPulseSequence') % diffusion MRI
        % fit ADC
        if any(strcmpi(this.fitopts.flag.getADC, {'y','yes'}))
            out = mati.dMRI.FitADC(data, this, out) ; 
        end
    end

    %% post-process 
    if any(strcmpi(this.fitopts.flag.postProcess, {'y','yes'})) 
        out = this.model.FcnPostProcess(out, this) ; 
    end

    %% convert data type
    if ~strcmpi(this.fitopts.fittingMethod, 'special')
        for n = 1:length(out.mapLabels)
            out.(out.mapLabels(n)) = single(out.(out.mapLabels(n))) ; 
        end
    end
    
end  % end of function




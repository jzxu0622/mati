classdef qMRI < mati.SignalModel
%% class definition of qMRI  
% qMRI can take different structure models
% Model choices: 
%           'SIRqMT_R1f_PSR_Sf':       selective inversion recovery (SIR) quantitative magnetizatio transfer (qMT)
%           'SIRqMT_R1f_PSR_Sf_kmf':       selective inversion recovery (SIR) quantitative magnetizatio transfer (qMT)
%           'R1rhoDispersion_R2_g2D_q2D':       R1rho dispersion
% NOTES: 
%       1. 
% -------------------------------------------------------------------------------------------------------------------------
% 
% -------------------------------------------------------------------------------------------------------------------------

    %% properties
    properties (SetAccess = private)
        structure
        defaultStructure
    end
    
    %% static methods
    methods (Static)
        % SIR qMT
        out = Signal_SIRqMT_R1f_PSR(parms,this) ; 
        out = Signal_SIRqMT_R1f_PSR_Sf(parms,this) ; 
        out = Signal_SIRqMT_R1f_PSR_Sf_Mfinf(parms,this) ; 
        out = Signal_SIRqMT_R1f_PSR_Sf_kmf(parms,this) ; 
        out = PostProcess_SIRqMT(out, this) ; 
        % R1rho dispersion
        out = Signal_R1rhoDispersion_R2_g2D_q2D(parms,this) ; 
    end

    %% other methods
    methods                
        % ------------------------------- Constructor -------------------------------------
        % MT should take two inputs: a struct (structure model) and an object (PulseSequence)
        function this = qMRI(varargin)
            if nargin == 0 , return ; end      % return an empty object
            for n = 1:length(varargin)
                if isa(varargin{n},'mati.PulseSequence')
                    this.pulse = varargin{n};
                elseif isstruct(varargin{n})
                    inputStructure = varargin{n};
                else
                    error('Inputs for qMRI should be StructureModel, PulseSequence')
                end
            end    

            %------------------------ setting signal function handle and default fitopts --------------------------
            % !!! Note that the DefaultFitopts.x0, lb, ub should all be column vectors !!!
            switch inputStructure.modelName
                % --------------------------------------- SIR qMT ------------------------------------------------
                case 'SIRqMT_R1f_PSR'                                                                                      % [PSR, R1f]
                    this.defaultStructure.modelName = 'SIRqMT_R1f_PSR'  ; this.defaultStructure.signalType = 'abs' ; 
                    this.parmsLabels = ["R1f", "PSR"] ;  this.parmsUnits = ["Hz", "a.u."] ; this.NumParms = 2 ; 
                    this.FcnSignal = @mati.qMRI.Signal_SIRqMT_R1f_PSR ; 
                    this.defaultFitopts.flag.preProcess = 'n' ; % this.FcnPreProcess = @mati.qMRI. ;      % no pre-processing function
                    this.defaultFitopts.flag.postProcess = 'y' ; this.FcnPostProcess = @mati.qMRI.PostProcess_SIRqMT ;      % post-processing function
                    this.defaultFitopts.x0 = [1, 0.1]' ;  this.defaultFitopts.lb = [0.01, 0.001]' ; this.defaultFitopts.ub = [5, 0.9]' ; 
                    this.defaultStructure.Sm = 0.83 ; this.defaultStructure.kmf = 12.5 ; this.defaultStructure.R1m = 0.55 ; this.defaultStructure.Mfinf = 1 ; this.defaultStructure.Sf = -1 ; 
                    % default fitting options
                    this.defaultFitopts.dictionary.R1fs = [0.2:0.05:2] ; this.defaultFitopts.dictionary.PSRs = [0:0.005:0.3] ; 
                    this.defaultFitopts.dictionary.parms = {this.defaultFitopts.dictionary.R1fs, this.defaultFitopts.dictionary.PSRs} ; 
                    this.defaultFitopts.priorDist.distName = 'gaussian' ; 
                    this.defaultFitopts.priorDist.pd.R1fs = normpdf(this.defaultFitopts.dictionary.R1fs,1,100) ; this.defaultFitopts.priorDist.pd.PSRs = normpdf(this.defaultFitopts.dictionary.PSRs,0.1, 10) ; 
                case 'SIRqMT_R1f_PSR_Sf'                                                                                      % [PSR, R1f, Sf]
                    this.defaultStructure.modelName = 'SIRqMT_R1f_PSR_Sf'  ; this.defaultStructure.signalType = 'abs' ; 
                    this.parmsLabels = ["R1f", "PSR", "Sf"] ; this.parmsUnits = ["Hz", "a.u.", "a.u."] ; this.NumParms = 3 ; 
                    this.FcnSignal = @mati.qMRI.Signal_SIRqMT_R1f_PSR_Sf ; 
                    this.defaultFitopts.flag.preProcess = 'n' ; % this.FcnPreProcess = @mati.qMRI. ;      % no pre-processing function
                    this.defaultFitopts.flag.postProcess = 'y' ; this.FcnPostProcess = @mati.qMRI.PostProcess_SIRqMT ;      % post-processing function
                    this.defaultFitopts.x0 = [1, 0.1, -0.95]' ;  this.defaultFitopts.lb = [0.01, 0.001, -1.5]' ; this.defaultFitopts.ub = [2, 0.9, -0.5]' ; 
                    this.defaultStructure.Sm = 0.83 ; this.defaultStructure.kmf = 12.5 ; this.defaultStructure.R1m = 0.55 ; this.defaultStructure.Mfinf = 1 ; 
                    % default fitting options
                    this.defaultFitopts.dictionary.R1fs = [0.2:0.025:2] ; this.defaultFitopts.dictionary.PSRs = [0:0.005:0.3] ; this.defaultFitopts.dictionary.Sfs = [-1.2:0.02:-0.5] ; 
                    this.defaultFitopts.dictionary.parms = {this.defaultFitopts.dictionary.R1fs, this.defaultFitopts.dictionary.PSRs, this.defaultFitopts.dictionary.Sfs} ; 
                    this.defaultFitopts.priorDist.distName = 'gaussian' ; 
                    this.defaultFitopts.priorDist.pd.R1fs = normpdf(this.defaultFitopts.dictionary.R1fs,1,100) ; this.defaultFitopts.priorDist.pd.PSRs = normpdf(this.defaultFitopts.dictionary.PSRs,0.1,10) ; this.defaultFitopts.priorDist.pd.Sfs = normpdf(this.defaultFitopts.dictionary.Sfs,-1, 100) ; 
                case 'SIRqMT_R1f_PSR_Sf_Mfinf'                                                                                      % [PSR, R1f, Sf, Mfinf]
                    this.defaultStructure.modelName = 'SIRqMT_R1f_PSR_Sf_Mfinf'  ; this.defaultStructure.signalType = 'abs' ; this.defaultStructure.Sm = 0.83 ; this.defaultStructure.kmf = 12.5 ; this.defaultStructure.R1m = 0.55 ; 
                    this.parmsLabels = ["R1f", "PSR", "Sf", "Mfinf"] ; this.parmsUnits = ["Hz", "a.u.", "a.u.", "a.u."] ; this.NumParms = 4 ; 
                    this.FcnSignal = @mati.qMRI.Signal_SIRqMT_R1f_PSR_Sf_Mfinf ; 
                    this.defaultFitopts.flag.preProcess = 'n' ; % this.FcnPreProcess = @mati.qMRI. ;      % no pre-processing function
                    this.defaultFitopts.flag.postProcess = 'y' ; this.FcnPostProcess = @mati.qMRI.PostProcess_SIRqMT ;      % post-processing function
                    % default fitting options
                    this.defaultFitopts.x0 = [1, 0.1, -0.95, 1]' ;  this.defaultFitopts.lb = [0.01, 0.001, -1.05, 0]' ; this.defaultFitopts.ub = [2, 0.9, -0.5, 1e5]' ; 
                    this.defaultFitopts.dictionary.R1fs = [0.2:0.025:2] ; this.defaultFitopts.dictionary.PSRs = [0:0.005:0.3] ; this.defaultFitopts.dictionary.Sfs = [-1.2:0.02:-0.5] ;  this.defaultFitopts.dictionary.Mfinfs = linspace(0, 1e5, 100) ; 
                    this.defaultFitopts.dictionary.parms = {this.defaultFitopts.dictionary.R1fs, this.defaultFitopts.dictionary.PSRs, this.defaultFitopts.dictionary.Sfs, this.defaultFitopts.dictionary.Mfinfs} ; 
                    this.defaultFitopts.priorDist.distName = 'gaussian' ; 
                    this.defaultFitopts.priorDist.pd.R1fs = normpdf(this.defaultFitopts.dictionary.R1fs,1,100) ; this.defaultFitopts.priorDist.pd.PSRs = normpdf(this.defaultFitopts.dictionary.PSRs,0.1,10) ; this.defaultFitopts.priorDist.pd.Sfs = normpdf(this.defaultFitopts.dictionary.Sfs,-1, 100) ;  this.defaultFitopts.priorDist.pd.Sfs = normpdf(this.defaultFitopts.dictionary.Mfinfs,1e2, 1e4) ; 
                case 'SIRqMT_R1f_PSR_Sf_kmf'                                                                                      % [PSR, R1f, Sf, kmf]
                    this.defaultStructure.modelName = 'SIRqMT_R1f_PSR_Sf_kmf'  ; this.defaultStructure.Sm = 0.83 ; this.defaultStructure.R1m = 1 ; this.defaultStructure.signalType = 'abs' ; 
                    this.parmsLabels = ["R1f", "PSR", "Sf", "kmf"] ; this.parmsUnits = ["Hz", "a.u.", "a.u.", "s^-1"] ; this.NumParms = 4 ; 
                    this.FcnSignal = @mati.qMRI.Signal_SIRqMT_R1f_PSR_Sf_kmf ; 
                    this.defaultFitopts.flag.preProcess = 'n' ; % this.FcnPreProcess = @mati.qMRI. ;      % no pre-processing function
                    this.defaultFitopts.flag.postProcess = 'y' ; this.FcnPostProcess = @mati.qMRI.PostProcess_SIRqMT ;      % post-processing function
                    % default fitting options
                    this.defaultFitopts.x0 = [1, 0.1, -0.95, 30]' ;  this.defaultFitopts.lb = [0.01, 0.001, -1.5, 0.01]' ; this.defaultFitopts.ub = [5, 0.9, -0.5, 500]' ; 
                    this.defaultStructure.R1m = 1 ; this.defaultStructure.Mfinf = 1 ; 
                    this.defaultFitopts.dictionary.R1fs = [0.2:0.05:2] ; this.defaultFitopts.dictionary.PSRs = [0:0.005:0.3] ; this.defaultFitopts.dictionary.Sfs = [-1.2:0.02:-0.5] ; this.defaultFitopts.dictionary.kmfs = [1:0.5:40] ; 
                    this.defaultFitopts.dictionary.parms = {this.defaultFitopts.dictionary.R1fs, this.defaultFitopts.dictionary.PSRs, this.defaultFitopts.dictionary.Sfs, this.defaultFitopts.dictionary.kmfs} ; 
                    this.defaultFitopts.priorDist.distName = 'gaussian' ; 
                    this.defaultFitopts.priorDist.pd.R1fs = normpdf(this.defaultFitopts.dictionary.R1fs,0.5,10) ; this.defaultFitopts.priorDist.pd.PSRs = normpdf(this.defaultFitopts.dictionary.PSRs,0.15,3) ; this.defaultFitopts.priorDist.pd.Sfs = normpdf(this.defaultFitopts.dictionary.Sfs,-1, 20) ; this.defaultFitopts.priorDist.pd.kmfs = normpdf(this.defaultFitopts.dictionary.kmfs,20, 400) ; 

                % --------------------------------------- R1rho dispersion ------------------------------------------------
                case 'R1rhoDispersion_R2_g2D_q2D'                                                                                      % [R2, g2D, q2D]
                    this.defaultStructure.modelName = 'R1rhoDispersion_R2_g2D_q2D'  ;  
                    this.parmsLabels = ["R2", "g2D", "q2D"] ; this.parmsUnits = ["Hz", "10^-12 T^2/s", "Hz"] ; this.NumParms = 3 ; 
                    this.FcnSignal = @mati.qMRI.Signal_R1rhoDispersion_R2_g2D_q2D ; 
                    this.defaultFitopts.flag.preProcess = 'n' ; % this.FcnPreProcess = @mati.qMRI. ;      % no pre-processing function
                    this.defaultFitopts.flag.postProcess = 'n' ; % this.FcnPostProcess = @mati.qMRI. ;      % no post-processing function
                    this.defaultFitopts.x0 = [30, 5, 30]' ;  this.defaultFitopts.lb = [5, 0.1, 10]' ; this.defaultFitopts.ub = [50, 10, 100]' ; 
                    % default fitting options
                    this.defaultFitopts.dictionary.R2s = 5:.2:50 ; this.defaultFitopts.dictionary.g2Ds = linspace(0.1, 10, 1e2) ; this.defaultFitopts.dictionary.q2Ds = linspace(10,100,200) ; 
                    this.defaultFitopts.dictionary.parms = {this.defaultFitopts.dictionary.R2s, this.defaultFitopts.dictionary.g2Ds, this.defaultFitopts.dictionary.q2Ds} ; 
                    this.defaultFitopts.priorDist.distName = 'gaussian' ; 
                    this.defaultFitopts.priorDist.pd.R2s = normpdf(this.defaultFitopts.dictionary.R2s,10,2000) ; this.defaultFitopts.priorDist.pd.g2Ds = normpdf(this.defaultFitopts.dictionary.g2Ds,1,1000) ; this.defaultFitopts.priorDist.pd.q2Ds = normpdf(this.defaultFitopts.dictionary.q2Ds,30,6000) ; 
                otherwise
                    error('%s: No matached structure.modelName',mfilename) ; 
            end
            
            % ------------------ update structure -----------------------
            this.structure = this.defaultStructure ; 
            names = fieldnames(inputStructure) ; 
            for n=1:length(names)
                if ~isfield(this.structure, names{n}) , error('%s: The input structure has a field that is not a field of mati.qMRI.structure',mfilename) ; end
                this.structure.(names{n}) = inputStructure.(names{n}) ; 
            end

            % -------------------- set other defaultFitopts fields --------------------------------
            this.defaultFitopts.fittingMethod = 'dictionary_matching' ;          % fittingMethod: {'dictionary_matching',{'nls','nlls','normal', 'general'}, 'bayesian','special'}
            this.defaultFitopts.priorDist.distName = 'gaussian' ;                        % prior distribution {{'none','uniform'}, 'gaussian', 'customized'}
            this.defaultFitopts.solverName = 'fmincon' ;          % NLS solver name: {'lsqcurvefit','lsqnonlin','fmincon'}
            this.defaultFitopts.noiseModel = 'none' ;       % {'none','simple','rician','meanrician'}
            this.defaultFitopts.options =optimset('Display','off') ; 
            this.defaultFitopts.NumStarts = 5 ; 
            % fmincon 
            this.defaultFitopts.Aeq = [] ; 
            this.defaultFitopts.beq = [] ; 
            this.defaultFitopts.Aineq = [] ; 
            this.defaultFitopts.bineq = [] ; 
            this.defaultFitopts.nonlcon = [] ; 
            % flags for many options
            this.defaultFitopts.flag.useGPU = 'y' ; 
            this.defaultFitopts.flag.indGPU = 1 ; 
            this.defaultFitopts.flag.denoise = 'y' ; 
            this.defaultFitopts.flag.degibbs = 'n' ; 
            this.defaultFitopts.flag.deivim = 'n' ; 
            this.defaultFitopts.flag.multistart = 'n' ; 
            this.defaultFitopts.flag.parfor = 'y' ; 
            
            if ~iscolumn(this.defaultFitopts.x0) && ~iscolumn(this.defaultFitopts.lb) && ~iscolumn(this.defaultFitopts.ub)
                error('%s: the DefaultFitopts.x0, lb, ub should all be column vectors',mfilename) ; 
            end
            
        end % End of Constructor
        
    end % End of Methods
    
end % End of class

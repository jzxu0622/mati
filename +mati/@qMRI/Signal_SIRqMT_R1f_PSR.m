function output = Signal_SIRqMT_R1f_PSR(parms, model)
%% SIR qMT with kmf=const with model parms = [R1f, PSR, Sf]
% INPUTS
%       parms: Input parameters. 
%               [option#1]: a cell array {R1f, PSR} and will perform ndgrid(R1f, PSR) to get all combinations of R1f nad PSR
%               [option#2]: a 2xN numeric array. Necessary for data fitting. !!!! Note: rows are varying pulse parameters; columns are varying structure parms !!!
%       model: signal model
% OUTPUTS
%       out:  calculated SIR qMT signal
% -------------------------------------------------------------------------------------------------------------------------
% NOTES: 
%       1. Rows are varying pulse parameters; columns are varying structual parms
%       2. Make sure pulse (column vector) .* parms (row vector) to match dimensions
% -------------------------------------------------------------------------------------------------------------------------

    %% check inputs
    if ~strcmp(model.structure.modelName, 'SIRqMT_R1f_PSR'), error('%s: The input structure.ModelName is not ''SIRqMT_R1f_PSR''',mfilename) ; end
    if ~isscalar(model.structure.kmf), error('%s: model.structure.kmf should a constant',mfilename); end

    if ~ismember(model.structure.signalType, {'abs','real'})
        error('%s: The input structure.signalType must be abs or real',mfilename) ; 
    end
    if iscell(parms)            % input cell array
        for n = 1:length(parms)
            if ~isnumeric(parms{n}), error('%s: The input parms\{%d\} should be numeric',mfilename,n); end     
        end
        if length(parms) ~= 2, error('%s: The input parms should take three (R1f, PSR) parameters',mfilename) ; end
        % set up parms dimensions
        R1f = parms{1}(:) ; PSR = parms{2}(:) ; 
        [R1f, PSR] = ndgrid(R1f, PSR) ; 
        parms = [R1f(:)'; PSR(:)'] ; 
    elseif isnumeric(parms)    % input matrix
        if size(parms,1) ~=2, error('%s: The input parms should be a 2 x N numetric array', mfilename) ; end
        R1f = parms(1,:) ; PSR = parms(2,:) ; 
    else
        error('%s: The input parms should be either a cell array or a 2xN numetric array',mfilename) ; 
    end
    
    % set Din the same dimension
    kmf = ones(size(R1f)) * model.structure.kmf ; 
    Sf = ones(size(R1f)) * model.structure.Sf ; 
    R1m = R1f ; 
    Sm = ones(size(R1f)) * model.structure.Sm ; 
    Mfinf = ones(size(R1f)) * model.structure.Mfinf ; 
    
    %% calculation of signals
    parms = [R1f(:)'; PSR(:)'; kmf(:)'; Sf(:)'; Mfinf(:)'; R1m(:)'; Sm(:)'] ; 
    output = mati.Physics.SIRqMTSignal(parms, model) ; 
   
end
    
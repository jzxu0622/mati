function output = Signal_R1rhoDispersion_R2_g2D_q2D(parms, model)
%% R1rho study with model parms = [R2, g2D, q2D]
% INPUTS
%       parms: Input parameters. 
%               [option#1]: a cell array {R1f, PSR, Sf} and will perform ndgrid(R1f, PSR, Sf) to get all combinations of R1f, PSR, and Sf
%               [option#2]: a 3xN numeric array. Necessary for data fitting. !!!! Note: rows are varying pulse parameters; columns are varying structure parms !!!
%       model: signal model
% OUTPUTS
%       out:  calculated SIR qMT signal
% -------------------------------------------------------------------------------------------------------------------------
% NOTES: 
%       1. Rows are varying pulse parameters; columns are varying structual parms
%       2. Make sure pulse (column vector) .* parms (row vector) to match dimensions
% -------------------------------------------------------------------------------------------------------------------------

    %% check inputs
    if ~strcmp(model.structure.modelName, 'R1rhoDispersion_R2_g2D_q2D'), error('%s: The input structure.ModelName is not ''R1rho_R2_g2D_q2D''',mfilename) ; end
    if iscell(parms)            % input cell array
        for n = 1:length(parms)
            if ~isnumeric(parms{n}), error('%s: The input parms\{%d\} should be numeric',mfilename,n); end     
        end
        if length(parms) ~= 3, error('%s: The input parms should take three (R2, g2D, q2D) parameters',mfilename) ; end
        % set up parms dimensions
        R2 = parms{1}(:) ; g2D = parms{2}(:) ; q2D = parms{3}(:) ; 
        [R2, g2D, q2D] = ndgrid(R2, g2D, q2D) ; 
        parms = [R2(:)'; g2D(:)'; q2D(:)'] ; 
    elseif isnumeric(parms)    % input matrix
        if size(parms,1) ~=3, error('%s: The input parms should be a 2 x N numetric array', mfilename) ; end
    else
        error('%s: The input parms should be either a cell array or a 2xN numetric array',mfilename) ; 
    end
    
    %% calculation of signals
    % parms: [R2; g2D; q2D] 
    % R1rho = mati.Physics.R1rhoDispersion(parms, model) ; 
    output = exp(-model.pulse.TSL .* mati.Physics.R1rhoDispersion(parms, model)) ; 
    % output = exp(-model.pulse.tsl.*(R2+(model.pulse.gamma^2*g2D)./((q2D).^2+model.pulse.fsl.^2))) ; 
    % output = mati.Physics.SIRqMTSignal([R1f(:)'; PSR(:)'; kmf(:)'; Sf(:)'; Mfinf(:)'; R1m(:)'; Sm(:)'], model) ; 
   
end
    
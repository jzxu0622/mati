function out = Signal_SMT_vax_Dax(parms, model)
%% Calculate DTI signals with model parms = [DTI]
% INPUTS
%       parms: Input parameters. 
%               [option#1]: a cell array {vax, Dax} and will perform ndgrid(vax, Dax) to get all combinations
%               [option#2]: a 2xN numeric array. Necessary for data fitting. !!!! Note: rows are varying pulse parameters; columns are varying structure parms !!!
%       model: signal model
% OUTPUTS
%       out:  calculated dMRI SMT signal
% -------------------------------------------------------------------------------------------------------------------------
% NOTES: 
%       1. Rows are varying pulse parameters; columns are varying structual parms
%       2. Make sure pulse (column vector) .* parms (row vector) to match dimensions
% -------------------------------------------------------------------------------------------------------------------------


    %% check inputs
    if ~strcmp(model.structure.modelName, 'SMT_vax_Dax'), error('%s: The input structure.ModelName is not ''SMT_vax_Dax''',mfilename) ; end
    if iscell(parms)            % input cell array
        for n = 1:length(parms)
            if ~isnumeric(parms{n}), error('%s: The input parms\{%d\} should be numeric',mfilename,n); end     
        end
        if length(parms)~= 2, error('%s: The input parms should take 2 (vax, Dax) parameters',mfilename) ; end
        % set up parms dimensions
        vax = parms{1}(:) ; Dax = parms{2}(:) ; 
        [vax, Dax] = ndgrid(vax, Dax) ; 
    elseif isnumeric(parms)    % input matrix
        if size(parms,1) ~= 2, error('%s: The input parms should be a 2 x N numetric array', mfilename) ; end
        vax = parms(1,:) ; Dax = parms(2,:) ;  
    else
        error('%s: The input parms should be either a cell array or a 2xN numetric array',mfilename) ; 
    end
    
    %% calculate two-compartmental SMT signals
    vax = vax(:)' ; Dax = Dax(:)' ; 
    % intra-axonal
    signal_ax = sqrt(pi)/2*erf(sqrt(model.pulse.b.*Dax))./sqrt(model.pulse.b.*Dax) ; 
    % extra-axonal
    Dex = (1-vax).*Dax ; 
    signal_ex = exp(-model.pulse.b.*Dex) .* sqrt(pi)/2.*erf(sqrt(model.pulse.b.*(Dax-Dex)))./sqrt(model.pulse.b.*(Dax-Dex)) ; 
    % if abs(Dax-Dex) < eps       % vax is very small 
    %     signal_ex = exp(-model.pulse.b.*Dex) ; 
    % else
    %     signal_ex = exp(-model.pulse.b.*Dex) .* sqrt(pi)/2.*erf(sqrt(model.pulse.b.*(Dax-Dex)))./sqrt(model.pulse.b.*(Dax-Dex)) ; 
    % end
    % total signal
    out = vax.*signal_ax + (1-vax).*signal_ex ; 
    out(model.pulse.b<eps,:) = 1 ;     
    % out(vax<eps) = exp(-model.pulse.b .* Dex) ; 

end
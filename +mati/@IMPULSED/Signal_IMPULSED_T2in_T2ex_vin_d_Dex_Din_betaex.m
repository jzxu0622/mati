function output = Signal_IMPULSED_T2in_T2ex_vin_d_Dex_Din_betaex(parms, model)
%% IMPULSED with Din=const, betaex=const with model parms = [vin, d, Dex]
% INPUTS
%       parms: Input parameters. 
%               [option#1]: a cell array {T2in, T2ex, vin, d, Dex} and will perform ndgrid(T2in, T2ex, vin,d, Dex, Din, betaex) to get all combinations of T2in, T2ex, vin, d, Dex, Din, betaex
%               [option#2]: a 5xN numeric array. Necessary for data fitting. !!!! Note: rows are varying pulse parameters; columns are varying structure parms !!!
%       model: signal model
% OUTPUTS
%       out:  calculated dMRI signal
% -------------------------------------------------------------------------------------------------------------------------
% NOTES: 
%       1. Rows are varying pulse parameters; columns are varying structual parms
%       2. Make sure pulse (column vector) .* parms (row vector) to match dimensions, e.g., b(column) .* Dex (row)
% -------------------------------------------------------------------------------------------------------------------------

    %% check inputs
    if ~strcmp(model.structure.modelName, 'IMPULSED_T2in_T2ex_vin_d_Dex_Din_betaex'), error('%s: The input structure.ModelName is not ''IMPULSED_T2in_T2ex_vin_d_Dex_Din_betaex''',mfilename) ; end

    if ~ismember(model.structure.geometry, {'plane','cylinder','sphere'})
        error('%s: The input structure.geometry must be plane, cylinder, or sphere geometry',mfilename) ; 
    end
    if iscell(parms)            % input cell array
        for n = 1:length(parms)
            if ~isnumeric(parms{n}), error('%s: The input parms\{%d\} should be numeric',mfilename,n); end     
        end
        if length(parms) ~= 7, error('%s: The input parms should take five (T2in, T2ex, vin, d, Dex, Din, betaex) parameters',mfilename) ; end
        % set up parms dimensions
        T2in = parms{1}(:) ; T2ex = parms{2}(:) ; vin = parms{3}(:) ; d = parms{4}(:) ; Dex = parms{5}(:) ; Din = parms{6}(:) ; betaex = parms{7}(:) ; 
        [T2in, T2ex, vin, d, Dex, Din, betaex] = ndgrid(T2in, T2ex, vin, d, Dex, Din, betaex) ; 
        parms = [T2in(:)'; T2ex(:)'; vin(:)'; d(:)'; Dex(:)'; Din(:)'; betaex(:)'] ; 
    elseif isnumeric(parms)    % input matrix
        if size(parms,1) ~=7, error('%s: The input parms should be a 7 x N numetric array', mfilename) ; end
    else
        error('%s: The input parms should be either a cell array or a 7xN numetric array',mfilename) ; 
    end
    
    %% calculation S{T2in, T2ex, vin, d, Dex, Din, betaex}
    output = parms(3,:).*exp(-model.pulse.TE./parms(1,:)).*mati.Physics.RestrictedDWISignal([parms(4,:); parms(6,:)], model) ...
        + (1-parms(3,:)).*exp(-model.pulse.TE./parms(2,:)).*exp(-model.pulse.b.*parms(5,:)) .*exp(-model.pulse.b.*model.pulse.f.*parms(7,:)) ; 
   
end
    
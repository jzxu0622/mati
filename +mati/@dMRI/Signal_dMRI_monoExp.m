function out = Signal_dMRI_monoExp(parms, model)
%% Calculate mono exponential dMRI with model parms = [ADC]
% INPUTS
%       parms: Input parameters. 
%               [option#1]: a cell array {ADC}
%               [option#2]: a 1xN numeric array. Necessary for data fitting. !!!! Note: rows are varying pulse parameters; columns are varying structure parms !!!
%       model: signal model
% OUTPUTS
%       out:  calculated dMRI signal
% -------------------------------------------------------------------------------------------------------------------------
% NOTES: 
%       1. Rows are varying pulse parameters; columns are varying structual parms
%       2. Make sure pulse (column vector) .* parms (row vector) to match dimensions, e.g., b(column) .* ADC (row)
% -------------------------------------------------------------------------------------------------------------------------
% Author: Junzhong Xu, 20251007
% -------------------------------------------------------------------------------------------------------------------------
% This function is a part of the MATI package. If you use this function in whole or in part, please cite the following: 
%  1. Xu J, et al. MATI: A GPU-accelerated toolbox for microstructural diffusion MRI simulation and data fitting with a graphical user interface. Magn Reson Imaging. 2025 Oct:122:110428. doi: 10.1016/j.mri.2025.110428.
%  2. https://github.com/jzxu0622/mati
% -------------------------------------------------------------------------------------------------------------------------

    %% check inputs
    if ~strcmp(model.structure.modelName, 'dMRI_monoExp'), error('%s: The input structure.ModelName is not ''dMRI_monoExp''',mfilename) ; end
    % if ~ismember(model.structure.geometry, {'plane','cylinder','sphere'})
    %     error('%s: The input structure.geometry must be plane, cylinder, or sphere geometry',mfilename) ; 
    % end
    if iscell(parms)            % input cell array
        for n = 1:length(parms)
            if ~isnumeric(parms{n}), error('%s: The input parms\{%d\} should be numeric',mfilename,n); end     
        end
        if length(parms)~= 1, error('%s: The input parms should take one (ADC) parameters',mfilename) ; end
        % set up parms dimensions
        ADC = parms{1}(:) ; 
        parms = ADC(:)' ; 
    elseif isnumeric(parms)    % input matrix
        if size(parms,1) ~=1, error('%s: The input parms should be a 1 x N numetric array', mfilename) ; end
    else
        error('%s: The input parms should be either a cell array or a 1xN numetric array',mfilename) ; 
    end
    
    %% calculate signals
    out = exp(-model.pulse.b .* parms) ; 
    
end
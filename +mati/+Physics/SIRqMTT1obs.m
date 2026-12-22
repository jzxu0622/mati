function T1obs = SIRqMTT1obs(parms, model)
%% Calculates SIR qMT T1obs/R1obs 
% 
% -------------------------------------------------------------------------------------------------------------------------
% INPUTS: 
%       parms: 
%           [R1f; pmf; kmf; Sf; Mfinf; R1m; Sm]
%       model:
%           model.pulse: pulse sequence parameters. The elements such as TI and TD should be scalars or matrices with the same dimensions
%           model.structure.signalType: signal is 'abs' or 'real' 
% OUTPUTS:
%       T1obs:  a row vector of T1obs [sec]
%       R1obs:  a row vector of R1obs [sec] 
% -------------------------------------------------------------------------------------------------------------------------
% NOTES:
%        1. 
% -------------------------------------------------------------------------------------------------------------------------
% Author: Junzhong Xu, 2012_02_08
% 
% -------------------------------------------------------------------------------------------------------------------------


    %% preliminary
    R1f  = parms(1,:) ; 
    pmf  = parms(2,:) ; 
    kmf  = parms(3,:) ; 
    Sf  = parms(4,:) ; 
    Mfinf = parms(5,:) ; 
    R1m = parms(6,:) ; 
    Sm = parms(7,:) ; 
    
    %% calculation
    % R1diff  = sqrt( (R1f-R1m+(pmf-1) .* kmf) .^ 2 + 4 * pmf .* kmf .* kmf ) ; 
    % R1plus  = 0.5 .* (R1f + R1m + (1+pmf).*kmf + R1diff) ; 
    % R1minus = R1plus - R1diff ; 
    R1minus = 0.5 .* (R1f + R1m + (1+pmf).*kmf - sqrt( (R1f-R1m+(pmf-1) .* kmf) .^ 2 + 4 * pmf .* kmf .* kmf )) ; 

    %% output results
    T1obs = 1 ./ R1minus ; 
    
end


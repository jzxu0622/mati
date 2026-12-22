function R1rho  = R1rhoDispersion(parms, model)
%% Calculates R1rho dispersion 
% 
% -------------------------------------------------------------------------------------------------------------------------
% INPUTS: 
%       parms: 
%           [R2; g2D; q2D]
%       model:
%           model.pulse: pulse sequence parameters. The element contains fsl: spin locking frequency
% OUTPUTS:
%           R1rho:   R1rho Nacq x size(parms,2)
% -------------------------------------------------------------------------------------------------------------------------
% NOTES:
%        1. 
% -------------------------------------------------------------------------------------------------------------------------
%
% Author: Junzhong Xu, Dec 12, 2024
% 
% -------------------------------------------------------------------------------------------------------------------------


    %% preliminary
    R2  = parms(1,:) ;              % Hz
    g2D  = parms(2,:) ;             % 10^-12 T^2/s
    q2D  = parms(3,:) ;             % Hz
    
    gamma = model.pulse.gamma /2/pi * 10 ;  % conversion so that fitted g2D has a unit of 10^-12 T^2/s
    FSL = model.pulse.FSL ;         % Hz

    %% calculation
    R1rho = R2 + gamma^2*g2D./((q2D).^2+FSL.^2) ; 

end


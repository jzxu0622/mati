function structure = SetT2Matrix(structure)
%% set the T2 relaxation of each grid point during each time step
% INPUTS
%       structure.T2: T2 values of all tissue types [ms]
% OUTPUTS
%       structure.T2: a column vector exp(-dt/T2) of all grid points if T2 needs to be considered. Otherwise, nothing is changed.
%
% -------------------------------------------------------------------------------------------------------------------

    if structure.useT2 == 'y'     % compartmental T2 needs to be considered
        T2 = structure.T2 ; 
        T2map = zeros(size(structure.tissue)) ; 
        for n=1:structure.Ncompt
            T2map(structure.tissue==n) = T2(min(n, length(T2))) ;       % if Ncompt > Ntype, the extra compartments are the last tissue type
        end
        structure.T2 = exp(-structure.dt ./ T2map(:)) ; 
    end

end

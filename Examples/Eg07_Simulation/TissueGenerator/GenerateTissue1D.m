%% generate 1D tissue for MATI simulation
%
%
% -----------------------------------------------------------------------------------


%%
clearvars
clc
 
 % output folder
flag.dir.output = fullfile('.','tissues') ; 
if ~isfolder(flag.dir.output)
    mkdir(flag.dir.output)
end

%% ------------- choose tissue type -------------------
tissueTypes = ["1DFree", "1DBounded", "1D2Compt"] ; 
% choose tissue type 
nTissueType = 3 ;       % 1, 2, 3

switch nTissueType
    case 1      % 1D Free water
        Nx = 50 ; dr = 0.2 ; D = 3.07 ; Pm = inf ; 
        % tissue property
        structure = mati.TissueStructure( ...
            'Ndim',         1, ...                             % dimension of the tissue structure 
            'Ntype',        1, ...                             % # of diffusion tissue types
            'Ncompt',     1, ...                             % # of diffusion compartments
            'N',               [Nx,1,1], ...                   % Number of grid points along three dimensions
            'dr',               dr, ...                % spatial resolution along three dimensions
            'D',               D, ...                         % diffusivity 
            'BC',            'rpbc', ...                   % Boundary condition: 'rpbc (revised periodic boundary condition)' or 'bounded'  at boundaries. Free water must be rpbc
            'tissue',        ones([Nx,1,1]) ...       % tissue array 
            ) ; 
    case 2      % 1DBounded
        % tissue property
        dr = 0.2 ; Nx = 50  ; D = 3.07 ; 
        property.d = Nx ;       % distance between two planes
        property.Din = 3.07 ;                      % intra-plane diffusivity
        % ---------- construct tissue structure object ----------------------
        structure = mati.TissueStructure( ...
            'Ndim',         1, ...                             % dimension of the tissue structure 
            'Ntype',        1, ...                             % # of diffusion tissue types
            'Ncompt',     1, ...                             % # of diffusion compartments
            'N',               [Nx,1,1], ...                   % Number of grid points along three dimensions
            'dr',              dr, ...                % spatial resolution along three dimensions
            'D',               D, ...                         % diffusivity 
            'BC',            'bounded', ...                   % Boundary condition: 'rpbc (revised periodic boundary condition)' or 'bounded'  at boundaries. Free water must be rpbc
            'tissue',        ones([Nx,1,1]), ...       % tissue array 
            'property',     property ...
            ) ; 

    case 3      % 1D2compt
        % define a 1D structure that contains 70% compartment#1 and 30% compartment#2
        vin = 0.7 ; dr = 0.2 ; Nx = 50 ; Din = 1.58 ; Dex = 2 ; 
        Nin = round(Nx*vin) ;       % 1D "intra-cellular" 
        property.nTissue = [1, 2] ;         % tissue grid value [1: extra, 2: intra] 
        tissue = ones([Nx,1]) * property.nTissue(1)  ;          % all "extra-cellular" 
        tissue(1:Nin) = ones([Nin,1]) * property.nTissue(2) ;       % "intra-cellular" 
        % tissue property
        property.d = Nin * dr ; 
        property.Din = Din ; 
        property.vin = Nin / Nx ; 
        % ---------- construct tissue structure object ----------------------
        structure = mati.TissueStructure( ...
            'Ndim',         1, ...                             % dimension of the tissue structure 
            'Ntype',        2, ...                             % # of diffusion tissue types
            'Ncompt',     2, ...                             % # of diffusion compartments
            'N',               [Nx,1,1], ...                   % Number of grid points along three dimensions
            'dr',               [1 1 1]*dr, ...                % spatial resolution along three dimensions
            'D',               [Dex, Din] , ...                  % diffusivity 
            'BC',            'rpbc', ...                        % Boundary condition: 'rpbc (revised periodic boundary condition)' or 'bounded'  at boundaries. Free water must be rpbc
            'Pm',            0.01, ...                         % cell membrane permeability, [μm/ms]  
            'tissue',        tissue , ...                     % tissue array 
            'property',     property ...
            ) ; 
    otherwise
        error('nTissueType cannot be found')
end

% calculate Finite Difference matrix
structure = mati.Simulator.SetFDMatrix(structure) ; 


%% save results
filename = sprintf('%s_%02d_%02d_%02d.mat', tissueTypes(nTissueType), structure.N(1), structure.N(2), structure.N(3)) ; 
save(fullfile(flag.dir.output, filename), 'structure')


%% End
disp('------ End of GenerateTissue1D.m-----------')
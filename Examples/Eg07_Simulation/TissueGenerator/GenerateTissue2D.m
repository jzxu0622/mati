function GenerateTissue2D()
    %% Generate some typical 2D tissue for MATI simulation
    % This function is usually for generating the cross sections of nerve tissues
    % 
    % -----------------------------------------------------------------------------------
    %  definition of directions
    %    | -----------> y
    %    |
    %    |
    %    |
    %    \/ x
    %
    % Outputs:
    %       structure.
    %                     .{parms}                % structure parameters such as N, D, T2, Pm, etc. 
    %                     .tissue                   % 2d matrix (element=1 extra-axonal space, =2 intra-axonal space, =3 myelin)
    %                     .property.               % tissue properties such as mean axon diameter, myeline 
    %                                   .AxD        % mean axon diameter
    %                                   .vin          % intra-axonal water fraction (myelin is insivile)
    %                                   .gRatio    % myelin g-ratio
    % -----------------------------------------------------------------------------------
    
    %% Preparation
    clearvars ; clc ; 
    % tissue value of [extracellular, axon, myelin] 
    property.nTissue = [1, 2, 3] ;                   
    
    % output folder
    flag.dir.output = fullfile('.','tissues') ; 
    if ~isfolder(flag.dir.output)
        mkdir(flag.dir.output)
    end
    
    %% ------------- choose tissue type -------------------
    % modify nStructureType to a value below:
    % 1: "2DFree"
    % 2: "2DBounded"
    % 3: "2D{MyelinatedAxon, DemyelinatedAxon}_{Square, Hexagonal}Array"
    nStructureType = 3 ;       

    % -------------------- set up structure ---------------------------
    % Modify the parameters based on  your needs
    switch nStructureType
        case 1      % 2Dfree
            Nx = 20 ; Ny = 20 ; dr = 0.1 ; D = 3.07 ; 
            tissue = ones([Nx, Ny]) * property.nTissue(1) ; 
            tissueFileName = 'Free' ; 
            % ---------- construct tissue structure object ----------------------
            structure = mati.TissueStructure( ...
                'Ndim',         2, ...                             % dimension of the tissue structure 
                'Ntype',        1, ...                             % # of diffusion tissue types
                'Ncompt',     1, ...                             % # of diffusion compartments
                'N',               [Nx,Ny,1], ...                % Number of grid points along three dimensions
                'dr',               [1 1 1]*dr, ...                % spatial resolution along three dimensions
                'D',               D , ...                           % diffusivity 
                'BC',            'rpbc', ...                       % Boundary condition: 'rpbc (revised periodic boundary condition)' or 'bounded'  at boundaries. Free water must be rpbc
                'tissue',        tissue , ...                     % tissue array 
                'property',     property ...
                ) ; 

        case 2      % 2DBounded
            Nx = 20 ; Ny = 20 ; dr = 0.1 ; D = 3.07 ; 
            tissue = ones([Nx, Ny]) * property.nTissue(1) ; 
            tissueFileName = 'Bounded' ; 
            % tissue property
            property.d = Nx * dr ; 
            property.Din = D ; 
            % ---------- construct tissue structure object ----------------------
            structure = mati.TissueStructure( ...
                'Ndim',         2, ...                             % dimension of the tissue structure 
                'Ntype',        1, ...                             % # of diffusion tissue types
                'Ncompt',     1, ...                             % # of diffusion compartments
                'N',               [Nx,Ny,1], ...                % Number of grid points along three dimensions
                'dr',               [1 1 1]*dr, ...                % spatial resolution along three dimensions
                'D',               D , ...                           % diffusivity 
                'BC',            'bounded', ...                       % Boundary condition: 'rpbc (revised periodic boundary condition)' or 'bounded'  at boundaries. Free water must be rpbc
                'tissue',        tissue , ...                     % tissue array 
                'property',     property ...
                ) ; 

        case 3      % "2D{MyelinatedAxon, DemyelinatedAxon}_{Square, Hexagonal}Array"
            Nx = 20 ; Ny = 20 ; dr = 0.1 ; Ds = [1.14, 1.18, 0.80] ; cs = [1 1 0.1] ; T2s = [219, 57.8, 19.9]  ; 
            tissue = ones([Nx, Ny]) * property.nTissue(1) ; 
            % tissue properties
            property.radiusAxon = [10] ;                      % [radius of axon], [# of voxel] 
            property.thicknessMyelin = 0 ;                      % [myelin thickness]], [# of voxel] !!! NOTE: must be 0 (no myelin) or a positive integer
            property.packing = 'Square' ; %'Hexagonal' ;            % regular packing array: 'Square', 'Hexagonal'
            property.spacing = [1, 1]*1 ;               % interaxon spacing along x & y direction, [# of voxels]
            property.np = [1, 1].*1;                           % number of unit cells repeated along each direction
            % ---------- construct tissue structure object ----------------------
            structure = mati.TissueStructure( ...
                'Ndim',         2, ...                             % dimension of the tissue structure 
                'Ntype',        3, ...                             % # of diffusion tissue types
                'Ncompt',     3, ...                             % # of diffusion compartments
                'N',               [Nx,Ny,1], ...                % Number of grid points along three dimensions
                'dr',               [1 1 1]*dr, ...                % spatial resolution along three dimensions
                'D',               Ds , ...                          % diffusivity 
                'T2',             T2s , ...                         % T2 [ms] 
                'Pm',            0, ...                             % cell membrane permeability, [μm/ms]  
                'BC',            'rpbc', ...                       % Boundary condition: 'rpbc (revised periodic boundary condition)' or 'bounded'  at boundaries. Free water must be rpbc
                'tissue',        tissue , ...                     % tissue array 
                'property',     property ...
                ) ; 
            structure = Generate2DAxon_RegularPacking(structure, property) ; 

            % tissie file name
            if structure.Ntype>=3 
                tissueName = 'MyelinatedAxon' ; 
            else
                tissueName = 'DemyelinatedAxon' ; 
            end
            tissueFileName = sprintf('%s_%sPacking', tissueName, property.packing) ; 

         otherwise
            error('nStructureType cannot be found')
    end
    
    % calculate Finite Difference matrix
    structure = mati.Simulator.SetFDMatrix(structure) ; 
        
    %% save results
    filename = sprintf('2D%s_%02d_%02d_%02d.mat', tissueFileName, structure.N(1), structure.N(2), structure.N(3)) ; 
    save(fullfile(flag.dir.output, filename), 'structure')
    
    
    %% End
    disp('------ End of GenerateTissue2D.m-----------')
end

%% Generate2DAxon_SquareArray() generates both myelinated and unmyelinated axons
function structure = Generate2DAxon_RegularPacking(structure, property) 
    % check inputs
    property.thicknessMyelin = round(property.thicknessMyelin) ; % ensure thicknessMyelin is an integer number of voxels
    property.radiusMyelin = property.radiusAxon + property.thicknessMyelin ;        % outer radius of myelin
    if property.thicknessMyelin < 0 
        errordlg('property.thicknessMyelin must be either 0 (no myelin) or an positive interger!')
    end
    if property.thicknessMyelin == 0 && structure.Ntype ~= 2 
        warning('If myelin does not exists (radiusMyelin==radiusAxon), structure.Ntype should be 2! Set structure.Ntype = 2') ; 
        structure.Ntype = 2 ; 
        structure.D = structure.D(1:2) ; structure.c = structure.c(1:2) ; structure.T2 = structure.T2(1:2) ; 
    end
    if property.thicknessMyelin > 0 && structure.Ntype < 3 
        warning('If myelin exists (thicknessMyelin >0), structure.Ntype should be 3! Set structure.Ntype = 3') ; 
        structure.Ntype = 3 ; 
        structure.D = structure.D(1:3) ; structure.c = structure.c(1:3) ;  structure.T2 = structure.T2(1:3) ;       % ensure D and c have three values
    end

    % always ensure structure.Ncompt = structure.Ntype
    structure.Ncompt = structure.Ntype ; 

    % determine spacing
    if property.spacing < 2*(property.radiusMyelin)
        warning('%s: The axon spacing should be larger than the axon+myelin diameter. Set spacing to the minimum value',mfilename) ; 
        property.spacing = [1 1] * (2*property.radiusMyelin + 2) ; 
    end

    % HexagonalArray
    if strcmpi(property.packing, 'hexagonal')
        if property.spacing(2) < round(property.spacing(1) * sqrt(3))
            warning('%s: The spacing(2) must be equal or larger than sqrt(3)*spacing(1)', mfilename)
            property.spacing(2) = round(property.spacing(1)*sqrt(3)) ; 
        end
    end


    % ----------------- construct tissue matrix with a buffer ----------------
    % total number of voxels along each axises
    structure.N = property.np .* property.spacing ;  
    % initialize tissue
    tissue = zeros(structure.N(1) + 1, structure.N(2) + 1) ; 

    % ----------------- determine centers of circles/axons ---------------
    centers = [ ] ; 
    % grid#1 for SquareArray
    cx = (0:property.np(1)) .* property.spacing(1) + 1 ; 
    cy = (0:property.np(2)) .* property.spacing(2) + 1 ; 
    for i = 1 : length(cx)
        for j = 1 : length(cy)
            centers = [ centers ; cx(i), cy(j) ] ; 
        end
    end

    % grid#2 for HexagonalArray
    if strcmpi(property.packing, 'hexagonal')
        cx = (0:(property.np(1)-1)) .* property.spacing(1) + round(property.spacing(1)/2) + 1; 
        cy = (0:(property.np(2)-1)) .* property.spacing(2) + round(property.spacing(2)/2) + 1; 
        for i = 1 : length(cx)
            for j = 1 : length(cy)
                centers = [ centers ; cx(i), cy(j) ] ; 
            end
        end
    end

    % ---------------- setting up tissue element values -------------
    for i = 1 : (structure.N(1) + 1 )
        for j = 1 : (structure.N(2) + 1)
            distancetemp = (i-centers(:, 1)).^2 + (j-centers(:, 2)).^2 ;
            if sum(sum(distancetemp <= property.radiusMyelin^2)) > 0       % myelin or axon
                if sum(sum(distancetemp <= property.radiusAxon^2)) > 0       
                    tissue(i,j) = property.nTissue(2) ;             % axon
                else
                    tissue(i,j) = property.nTissue(3) ;             % myelin
                end
            else
                tissue(i,j) = property.nTissue(1) ;             % extracellular
            end
        end %for, j
    end %for,i

    % ----------- finalize tissue --------------
    % cut off the buffer
    tissue = tissue(1:structure.N(1), 1:structure.N(2)) ; 
    % shift the center of circle/axon to the center of the tissue matrix
    Nsh = floor(property.spacing./2) ; 
    structure.tissue = circshift(tissue, Nsh ) ; 

    % ---------- finalize structure ---------------
    [Nx, Ny] = size(tissue) ; 
    structure.N = [Nx, Ny, 1] ; 
    % structure.size = prod(structure.N) ; 

    % ----------- structural information ---------------
    % number of axon in the computing domain
    if strcmpi(property.packing, 'square')      % one axon in each square pakcing array
        Naxon = prod(property.np)  ;
    elseif strcmpi(property.packing, 'hexagonal')       % two axons in each square packing array
        Naxon = prod(property.np) * 2 ;
    end
    Nr = sqrt(sum(structure.tissue(:)==property.nTissue(2))/Naxon/pi) ; 
    % mean axon diameter
    structure.property.d = Nr * sqrt(prod(structure.dr(1:2))) * 2 ; % *2: radius --> diameter
    structure.property.Din = structure.D(2) ; 
    % intra-axonal volume fraction EXCLUDING myelin
    structure.property.vin = sum(structure.tissue(:)==property.nTissue(2)) / sum((structure.tissue(:)==property.nTissue(2)) | (structure.tissue(:)==property.nTissue(1))) ; 
    % update myeln g ratio based on area
    if ismember(property.nTissue(3), structure.tissue)      % exist myelin
        Nmyelin = sum(structure.tissue(:)>1) ; Naxon = sum(structure.tissue(:)==2) ; 
        structure.property.gRatio = sqrt(Naxon/Nmyelin) ; 
    end
end


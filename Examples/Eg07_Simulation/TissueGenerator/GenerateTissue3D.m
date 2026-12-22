function GenerateTissue3D()
    %% Generate some typical 3D tissue for MATI simulation
    % This function is usually for generating modeled tisues consiting of packed cells 
    % 
    % -----------------------------------------------------------------------------------
    %  Definition of directions: 1st and 2nd dimension are x-axis and y-axis, 3rd dimension is along z-axis
    %    | -----------> y
    %    |
    %    |
    %    |
    %    \/ x
    %
    % Outputs:
    %       structure.
    %                     .{parms}                 % structure parameters such as N, D, T2, Pm, etc. 
    %                     .tissue                    % 3d matrix (element=1 extra-cellular space, =2 intra-cellular space, =3 )
    %                     .property.                % tissue properties such as mean axon diameter, myeline 
    %                                   .d              % mean cell diameter
    %                                   .vin            % intra-cellulal water fraction (myelin is insivile)
    %                                   .NCRatio   % nuclear-to-cytoplasmic ratio
    % -----------------------------------------------------------------------------------
    
    % Preparation
    clearvars
    % tissue value of [extracellular, axon, myelin] 
    property.nTissue = [1, 2, 3] ;                   
    
    % output folder
    flag.dir.output = fullfile('.','tissues') ; 
    if ~isfolder(flag.dir.output)
        mkdir(flag.dir.output)
    end
    
    % ------------- choose tissue type -------------------
    % modify nStructureType to a value below:
    % 1: "3DFree"
    % 2: "3DBounded"
    % 3: "3D{NucleatedCell, HomogenousCell}_{SC, BCC, FCC}Packing"
    % 4: "3D{NucleatedCell, HomogenousCell}_RandomPacking"
    nStructureType = 2 ;       

    % -------------------- set up structure ---------------------------
    % Modify the parameters based on  your needs
    switch nStructureType
        case 1      % 3Dfree
            Ns = [20, 20, 20] ; dr = 0.5 ; D = 3.07 ; 
            tissue = ones([Ns(1), Ns(2), Ns(3)]) * property.nTissue(1) ; 
            tissueFileName = 'Free' ; 
            % ---------- construct tissue structure object ----------------------
            structure = mati.TissueStructure( ...
                'Ndim',         3, ...                             % dimension of the tissue structure 
                'Ntype',        1, ...                             % # of diffusion tissue types
                'Ncompt',     1, ...                             % # of diffusion compartments
                'N',               Ns , ...                % Number of grid points along three dimensions
                'dr',               dr, ...                % spatial resolution along three dimensions
                'D',               D , ...                           % diffusivity 
                'BC',            'rpbc', ...                       % Boundary condition: 'rpbc (revised periodic boundary condition)' or 'bounded'  at boundaries. Free water must be rpbc
                'tissue',        tissue , ...                     % tissue array 
                'property',     property ...
                ) ; 
        case 2      % 3DBounded
            Ns = [20, 20, 20] ; dr = 0.5 ; D = 3.07 ; 
            tissue = ones([Ns(1), Ns(2), Ns(3)]) * property.nTissue(1) ; 
            tissueFileName = 'Bounded' ; 
            % ---------- construct tissue structure object ----------------------
            structure = mati.TissueStructure( ...
                'Ndim',         3, ...                             % dimension of the tissue structure 
                'Ntype',        1, ...                             % # of diffusion tissue types
                'Ncompt',     1, ...                             % # of diffusion compartments
                'N',               Ns , ...                % Number of grid points along three dimensions
                'dr',               dr, ...                % spatial resolution along three dimensions
                'D',               D , ...                           % diffusivity 
                'BC',            'bounded', ...                       % Boundary condition: 'rpbc (revised periodic boundary condition)' or 'bounded'  at boundaries. Free water must be rpbc
                'tissue',        tissue , ...                     % tissue array 
                'property',     property ...
                ) ; 
        case 3      % "3D{NucleatedCell, HomogenousCell}_{SC, BCC, FCC}Packing"
            % tissue properties
            property.radiusCell = [10] ;                      % cell radius, [# of voxel] 
            property.radiusNucleus = [8] ;                     % nucleus radius, [# of voxel]
            property.NCRatio = property.radiusNucleus^2 / (property.radiusCell^2 - property.radiusNucleus^2) ;                      % Nucleus-to-cytoplasmic ratio = nucleus area / (cell area - nucleus area) 
            property.packing = 'FCC' ;            % regular packing: 'SC' (simple cubic), 'BCC' (Body-Centered Cubic), 'FCC' (Face-Centered Cubic)
            property.spacing = [1, 1, 1]*1 ;               % interaxon spacing along x & y direction, [# of voxels]
            property.np = [1, 1, 1].*1;                           % number of unit cells repeated along each direction
            Ns = [20, 20, 20] ; dr = 0.5 ; Ds = [2, 1.58, 2] ; 
            tissue = ones([Ns(1), Ns(2), Ns(3)]) * property.nTissue(1) ; 
            % ---------- construct tissue structure object ----------------------
            structure = mati.TissueStructure( ...
                'Ndim',         3, ...                             % dimension of the tissue structure 
                'Ntype',        3, ...                             % # of diffusion tissue types
                'Ncompt',     3, ...                             % # of diffusion compartments
                'N',               Ns, ...                % Number of grid points along three dimensions
                'dr',              dr, ...                % spatial resolution along three dimensions
                'D',               Ds , ...                          % diffusivity 
                'T2',             T2s , ...                         % T2 [ms] 
                'Pm',            0, ...                             % cell membrane permeability, [μm/ms]  
                'BC',            'rpbc', ...                       % Boundary condition: 'rpbc (revised periodic boundary condition)' or 'bounded'  at boundaries. Free water must be rpbc
                'tissue',        tissue , ...                     % tissue array 
                'property',     property ...
                ) ; 
            
            structure = Generate3DCell_RegularPacking(structure, property) ; 

            % save results
            if structure.Ntype>=3 
                tissueName = 'NucleatedCell' ; 
            else
                tissueName = 'HomogenousCell' ; 
            end

            tissueFileName = sprintf('%s_%sPacking', tissueName, property.packing) ; 
        otherwise
            error('nStructureType cannot be found')
    end
    
    % calculate Finite Difference matrix
    structure = mati.Simulator.SetFDMatrix(structure) ; 
    
    
    % save results
    filename = sprintf('3D%s_%02d_%02d_%02d.mat', tissueFileName, structure.N(1), structure.N(2), structure.N(3)) ; 
    save(fullfile(flag.dir.output, filename), 'structure')
    
    
    % End
    disp('------ End of GenerateTissue3D.m-----------')
end



%% Generate3DCell_RegularPacking() generates both myelinated and unmyelinated axons
function structure = Generate3DCell_RegularPacking(structure, property) 
    % check inputs
    if property.radiusCell < property.radiusNucleus
        warning('Radius of cell should be the same (no cytoplasm) or larger than the radius of nucleus! Set radiusCell = radiusNucleus i.e., no cytoplasm exists')
        property.radiusCell = property.radiusNucleus ; 
        structure.Ntype = 2 ; 
        structure.D = structure.D([1,3]) ; structure.c = structure.c([1,3]) ; structure.T2 = structure.T2([1,3]) ; 
    end
    if (property.radiusCell == property.radiusNucleus) 
        if structure.Ntype==3
            warning('If cytoplasm does not exists (radiusCell==radiusNucleus), structure.Ntype should be 2! Set structure.Ntype = 2') ; 
            structure.Ntype = 2 ; 
        end
        structure.D = structure.D([1,3]) ; structure.c = structure.c([1,3]) ; structure.T2 = structure.T2([1,3]) ; 
    end
    if property.radiusNucleus==0        % no nucleus
        structure.Ntype = 2 ; 
        structure.D = structure.D([1,2]) ; structure.c = structure.c([1,2]) ;  structure.T2 = structure.T2([1,2]) ;       % ensure D and c have three values
    elseif property.radiusNucleus < 0 
        error('radius of Nucleus cannot be smaller than 0!')
    else
        if structure.Ntype==2
            warning('If both nucleus and cytoplasm exist, Ntype should be 3 or more! Set structure.Ntype=3') ; 
            structure.Ntype = 3 ; 
        end
        structure.D = structure.D(1:3) ; structure.c = structure.c(1:3) ;  structure.T2 = structure.T2(1:3) ;       % ensure D and c have three values
    end

    % always ensure structure.Ncompt = structure.Ntype for now. Ncompt could be larger than Ntype if more cells are used and individual cell signals are needed. 
    structure.Ncompt = structure.Ntype ; 

    % determine spacing
    switch lower(property.packing)
        case 'sc'
            if property.spacing < 2*(property.radiusCell)
                warning('%s: The cell spacing should be larger than the cell diameter. Set spacing to the minimum value',mfilename) ; 
                property.spacing = [1 1 1] * (2*property.radiusCell + 1) ; 
            end
        case 'bcc'
            if floor(property.spacing*sqrt(3)/2) < sum(property.radiusCell)*2 + 2  
                property.spacing = [1;1;1].*ceil((sum(property.radiusCell)*2 + 1).*2./sqrt(3)) ; 
            end
        case 'fcc'
            if floor(property.spacing/sqrt(2)) < property.radiusCell*2 + 2  
                %    error('spacing is too small') ; 
                property.spacing = [1;1;1].*ceil((property.radiusCell*2 + 1).*sqrt(2)) + 0 ; 
                property.sp2 = ceil(property.spacing./2) ; 
            end
        case 'random'
        otherwise
            error('The packing must be SC, BCC, FCC, or random')
    end

    % ----------------- construct tissue matrix with a buffer ----------------
    % total number of voxels along each axises
    structure.N = property.np .* property.spacing ;  
    structure.size = prod(structure.N) ; 
    % initialize tissue
    tissue = zeros([structure.N(1) + 1, structure.N(2) + 1,structure.N(3)+1]) ; 

    % ----------------- determine centers of circles/axons ---------------
    centers = [ ] ; 
    % grid 1, cubic grid for all SC, BCC, and FCC
    cx = (0:property.np(1)) .* property.spacing(1) + 1 ; 
    cy = (0:property.np(2)) .* property.spacing(2) + 1 ; 
    cz = (0:property.np(3)) .* property.spacing(3) + 1 ; 
    
    for i = 1 : length(cx)
        for j = 1 : length(cy)
            for k = 1 : length(cz)
                centers = [ centers ; cx(i), cy(j), cz(k) ] ; 
            end
        end
    end

    % grid 2, body centers, for BCC only 
    if strcmpi(property.packing, 'BCC')
        cx = (0:(property.np(1)-1)) .* property.spacing(1) + round(property.spacing(1)/2) + 1; 
        cy = (0:(property.np(2)-1)) .* property.spacing(2) + round(property.spacing(2)/2) + 1; 
        cz = (0:(property.np(3)-1)) .* property.spacing(3) + round(property.spacing(3)/2) + 1; 
        for i = 1 : length(cx)
            for j = 1 : length(cy)
                for k = 1 : length(cz)
                    centers = [ centers ; cx(i), cy(j), cz(k) ] ; 
                end
            end
        end
    end

        % grid 2, on surfaces, 
    if strcmpi(property.packing, 'FCC')
        c1 = [centers(:,1),centers(:,2)+property.sp2(2),centers(:,3)+property.sp2(3)] ; 
        c2 = [centers(:,1)+property.sp2(1),centers(:,2),centers(:,3)+property.sp2(3)] ; 
        c3 = [centers(:,1)+property.sp2(1),centers(:,2)+property.sp2(2),centers(:,3)] ; 
        
        ind1=[ ] ; ind2=[ ] ; ind3=[ ] ;
        for n=1:size(centers,1)
            if c1(n,1)>(structure.N(1)+1) || c1(n,2)>(structure.N(2)+1) || c1(n,3)>(structure.N(3)+1) 
                ind1 = [ind1; n] ; 
            end
            if c2(n,1)>(structure.N(1)+1) || c2(n,2)>(structure.N(2)+1) || c2(n,3)>(structure.N(3)+1) 
                ind2 = [ind2; n] ; 
            end
            if c3(n,1)>(structure.N(1)+1) || c3(n,2)>(structure.N(2)+1) || c3(n,3)>(structure.N(3)+1) 
                ind3 = [ind3; n] ; 
            end
        end
        
        c1 = removerows(c1,ind1') ;         c2 = removerows(c2,ind2') ;         c3 = removerows(c3,ind3') ;
        centers=[centers;c1;c2;c3] ; 
    end

    % ---------------- setting up tissue element values -------------
    % setting up elements
    for i = 1:(structure.N(1)+1)
        for j = 1:(structure.N(2)+1)
            for k = 1:(structure.N(3)+1)
                distancetemp = sqrt((i-centers(:, 1)).^2 + (j-centers(:, 2)).^2 + (k-centers(:, 3)).^2) ;
    
                if sum(distancetemp(:) < property.radiusCell) > 0                  % intracellular
                    if sum(distancetemp(:) < property.radiusNucleus) > 0       % nucleus
                        tissue(i,j,k) = property.nTissue(3) ; 
                    else
                        tissue(i,j,k) = property.nTissue(2) ;
                    end
                else                                                                                        % extracellular
                    tissue(i,j,k) = property.nTissue(1) ; 
                end
            end
        end %for, j
    end %for,i

    % ----------- finalize tissue --------------
    % cut off the extra 
    tissue = tissue(1:structure.N(1), 1:structure.N(2), 1:structure.N(3)) ; 

    % shift the cell to the center, 
    Nsh = round(property.spacing/2) ; 
    structure.tissue = circshift(tissue, Nsh ) ; 

    % ---------- finalize structure ---------------
    [Nx, Ny, Nz] = size(structure.tissue) ; 
    structure.N = [Nx, Ny, Nz] ; 
    structure.size = prod(structure.N) ; 

    % -----------------------------------------------
    % structural information 
    % -----------------------------------------------
    switch lower(property.packing)
        case 'sc'
            NCell = prod(property.np) ;             % one cell in each SC unit cell
        case 'bcc'
            NCell = prod(property.np) *2 ;          % two cell in each BCC unit cell
        case 'fcc'
            NCell = prod(property.np) *4 ;          % three cell in each FCC  unit cell 
    end            
    Nr = (sum(structure.tissue(:)~=property.nTissue(1))/NCell/pi*3/4)^(1/3) ; 
    % mean cell diameter
    structure.property.d = Nr * prod(structure.dr(1:3))^(1/3) *2 ;      % *2: radius --> diameter
    structure.property.Din = structure.D(2) ; 
    % intracellular volume fraction INCLUDING both nuclei and cytoplasm
    structure.property.vin = sum(structure.tissue(:)~=property.nTissue(1)) / structure.size ; 
    % update NC ratio based on area
    if ismember(property.nTissue(3), structure.tissue)      % exist nuclei
        structure.property.NCRatio =  (sum(structure.tissue(:)==property.nTissue(3)) / sum(structure.tissue(:)==property.nTissue(2)))^(2/3) ; 
    end
end
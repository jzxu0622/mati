classdef TissueStructure
%% class definition of TissueStructure which stores microstructure for MATI simulations
%
% -------------------------------------------------------------------------------------------------------------------------

    properties (GetAccess='public')
        % Finite Difference method related properties
        scheme = 'exp' ;      % discretization scheme
        BC string {mustBeMember(BC, ["rpbc", "bounded"])} = 'rpbc' ;      % Boundary condition: 'rpbc (revised periodic boundary condition)' or 'bounded'  at boundaries. Free water must be rpbc
        % tissue properties
        Ndim  {mustBeMember(Ndim, [1, 2, 3])}                % the spatical dimension of the structure
        N {mustBeInteger, mustBePositive}            % number of simulation points
        dr {mustBeNumeric, mustBePositive}            % spatial steps

        Ntype {mustBeInteger, mustBePositive}           % # of diffusion compartment types
        Ncompt {mustBeInteger, mustBePositive}          % # of diffusion compartments
        Dfree {mustBeNumeric, mustBeNonnegative} = 3.07         % [μm^2/ms], diffusion coefficient of free water. = 3.07 μm^2/ms at 37.5ºC, = 2.02 μm^2/ms at 20ºC 
        cfree {mustBeNumeric, mustBeNonnegative} = 1         % % free water concentration, default = 1 [a.u.] 

        D {mustBeNumeric, mustBeNonnegative}             % compartmental diffusivity, [μm^2/ms] 
        c {mustBeNumeric, mustBeNonnegative} = 1            % water concentration, default = 1 [a.u.]
        useT2 (1,1) string {mustBeMember(useT2, ["y", "n"])} = "n"       % consider T2 relaxation? default is "n"
        T2 {mustBeNumeric, mustBeNonnegative} = inf                      % T2 relaxation time [ms]
        Pm {mustBeNumeric, mustBeNonnegative} = inf            % permeability [μm/ms] 

        tissue {mustBeNumeric}                                            % discretized tissue 
        property (1,1) struct                                               % tissue property struct, including d, vin, Din, Dex, etc. 

        FDMatrix (1,1) struct                                               % Finite Difference matrix for simulation
        coordRange {mustBeNumeric}
        rpbcFactorX {mustBeNumeric}
        rpbcFactorY {mustBeNumeric}
        rpbcFactorZ {mustBeNumeric}
    end
    
    properties (Dependent)        % dependent properties
        size (1,1) {mustBeInteger, mustBePositive}              % total number of tissue grid points
        dt (1,1)   {mustBeNumeric, mustBePositive}              % temporal step dt is determined by the CFL condition
    end

    methods
        function out = get.size(this)
            if ~isempty(this.N) , out = prod(this.N) ; else , out = [] ; end
        end
        function out = get.dt(this)
            out = min(this.dr).^2/ this.Dfree/2 /this.Ndim * 0.8 ; 
        end
        
        %%%%%%%%%%%%%% Constructor %%%%%%%%%%%%%%%%%%
        function this = TissueStructure(varargin)
            % -------------- read all inputs ------------------
            switch nargin
                case 0      % empty object
                    names = [] ; 
                case 1      % One struct input
                    if ~isstruct(varargin{1}) , error('%s: If there is one input, it should be a struct',mfilename) ; end
                    names = fieldnames(varargin{1});
                    values = cell(size(names));
                    for n = 1:length(names)
                        values{n} = varargin{1}.(names{n});
                        % if strcmp(names{i},'Nacq'), superStruct.Nacq = values{i}; end
                    end
                otherwise        % nargin >= 2, construction using pairs of ['property',value]
                    if rem(nargin, 2)~=0,     error('%s: The input should be a struct or in pairs of [''property'', value])',mfilename) ; end
                    names = varargin(1:2:end) ; 
                    values = varargin(2:2:end) ; 
                    if size(names) ~= size(values) , error('%s: The input should be pairs of [''property'',value])',mfilename) ; end
                    for narg=1:length(names)
                        if ~isstring(names{narg}) && ~ischar(names{narg}) , error('%s: The input should be (struct) or (Nacq,[""property"",value,...]', mfilename) ; end
                    end
            end
            % --------------- construct object ----------------------
            % set all TissueStructure properties and check values
            propertyNames = properties(this) ; 
            for n=1:length(names)
                if ~ismember(names{n}, propertyNames), error('%s: The input property name is not recognized',mfilename) ; end
                this.(names{n}) = values{n} ; 
            end

            % -------------- check parameters --------------------
            if ~isvector(this.N) || length(this.N)~=3,                 error('%s: N must be a 1x3 vector', mfilename) ;             end
            if length(size(this.tissue))>3 ,                 error('%s: Tissue can only be a 1D, 2D, or 3D matrix', mfilename) ;             end
            for n=1:3
                if this.N(n) ~= size(this.tissue, n) 
                    error('%s: N = [%d, %d, %d] but the tissue size is [%d, %d, %d]', mfilename, this.N(1), this.N(2), this.N(3), size(this.tissue,1), size(this.tissue,2), size(this.tissue,3)) ; 
                end
            end

            if this.Ncompt < this.Ntype,                 error('%s: Ncompt = %d < Ntype = %d. Ncompt should be >= Ntype', mfilename, this.Ncompt, this.Ntype) ;             end
            if isscalar(this.dr),                 this.dr = ones([1, 3]) * this.dr ;             end

            if isscalar(this.D),                 this.D = ones([1, this.Ntype]) * this.D ;             end
            if isscalar(this.c),                 this.c = ones([1, this.Ntype]) * this.c ;             end
            if isscalar(this.T2),                 this.T2 = ones([1, this.Ntype]) * this.T2 ;             end

            if any(this.D > this.Dfree),                error('%s: At least one D is larger than Dfree') ;             end
            if any(this.c > this.cfree),                error('%s: At least one c is larger than cfree') ;             end

        end % End of Constructor
    end % End of methods

end




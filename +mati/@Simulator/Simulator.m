classdef Simulator
%% class defination of Simulator to simulate MR signals
%
% -------------------------------------------------------------------------------------------------------------------------

    properties
        structure (1,1) mati.TissueStructure              % mati.TissueStructure object 
        pulse (1,1) mati.PulseSequence                   % mati.DiffusionPulseSequence object
    end
    
    methods (Static)
        [status, msg] = CheckParameters(structure, pulse) ; 
        structure = LoadTissue(structure, file, flag) ; 
        [signal, comptSignals] = RunSim(structure, acqPulses, flag) ; 
        [structure, pulse] = SetCoordRange(structure, pulse) ; 
        structure = SetFDMatrix(structure) ; 
        structure = SetT2Matrix(structure) ; 
        pulse = SetGradShape(pulse) ; 
        M = SimSignal(structure, pulse, flag) ; 
    end
        
    methods        
        function this = set.structure(this, structure)
            this.structure = structure ; 
        end
        function this = set.pulse(this, pulse)
            this.pulse = pulse ; 
        end
        
        function this = Simulator(varargin)
            switch nargin
                case 2          % a mati.TissueStructure object and a mati.PulseSequence object 
                    if isa(varargin{1}, 'mati.TissueStructure') && isa(varargin{2}, 'mati.PulseSequence')
                        this.structure = varargin{1} ; 
                        this.pulse = varargin{2} ; 
                    elseif isa(varargin{1}, 'mati.PulseSequence') && isa(varargin{2}, 'mati.TissueStructure') 
                        this.pulse = varargin{1} ; 
                        this.structure = varargin{2} ; 
                    else
                        error('%s: mati.Simulator takes two inputs: a mati.TissueStructure object and a mati.PulseSequence object', mfilename) ; 
                    end
                otherwise
                    error('%s: Input should be a mati.TissueStructure object and a mati.PulseSequence object', mfilename) ; 
            end % End of switch nargin
            
        end % End of constructor
        
    end % End of Methods
    
end % End of class

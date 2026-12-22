classdef SignalModel
%% class definiation of SignalModal
%
% -------------------------------------------------------------------------------------------------------------------------

    properties (SetAccess = protected)
        parms
        parmsLabels
        parmsUnits
        NumParms
        FcnSignal               % The signal function 
        FcnPreProcess       % The function to pre-process data 
        FcnPostProcess      % The function to post-process results 
        pulse
        defaultFitopts
    end
    properties (Dependent)

    end

    methods
%         function this = get.NumParms(this) 
%             this.NumParms = length(this.parmsLabels) ; 
%         end
    end

end


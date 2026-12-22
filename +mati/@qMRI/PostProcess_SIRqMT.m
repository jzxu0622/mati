function fitout = PostProcess_SIRqMT(fitout, fitpars)
%% post-process SIRqMT fitout to include R1obs and T1obs

    switch fitpars.model.structure.modelName 
        case 'SIRqMT_R1f_PSR'
            R1f = fitout.R1f(fitout.data.mask) ; pmf = fitout.PSR(fitout.data.mask) ; 
            kmf = ones(size(R1f)) * fitpars.model.structure.kmf ; 
            Sf = ones(size(R1f)) * fitpars.model.structure.Sf ; 
            R1m = R1f ; 
            Sm = ones(size(R1f)) * fitpars.model.structure.Sm ; 
            Mfinf = ones(size(R1f)) * fitpars.model.structure.Mfinf ; 
        case 'SIRqMT_R1f_PSR_Sf'
            R1f = fitout.R1f(fitout.data.mask) ; pmf = fitout.PSR(fitout.data.mask) ; Sf = fitout.Sf(fitout.data.mask) ; 
            kmf = ones(size(R1f)) * fitpars.model.structure.kmf ; 
            R1m = R1f ; 
            Sm = ones(size(R1f)) * fitpars.model.structure.Sm ; 
            Mfinf = ones(size(R1f)) * fitpars.model.structure.Mfinf ; 
        case 'SIRqMT_R1f_PSR_Sf_kmf'
            R1f = fitout.R1f(fitout.data.mask) ; pmf = fitout.PSR(fitout.data.mask) ; Sf = fitout.Sf(fitout.data.mask) ; kmf = fitout.kmf(fitout.data.mask) ; 
            R1m = R1f ; 
            Sm = ones(size(R1f)) * fitpars.model.structure.Sm ; 
            Mfinf = ones(size(R1f)) * fitpars.model.structure.Mfinf ; 
        case 'SIRqMT_R1f_PSR_Sf_Mfinf'
            R1f = fitout.R1f(fitout.data.mask) ; pmf = fitout.PSR(fitout.data.mask) ; Sf = fitout.Sf(fitout.data.mask) ; Mfinf = fitout.Mfinf(fitout.data.mask) ; 
            kmf = ones(size(R1f)) * fitpars.model.structure.kmf ; 
            R1m = R1f ; 
            Sm = ones(size(R1f)) * fitpars.model.structure.Sm ; 
    end

    %% calculate T1obs, R1obs 
    % NOTE: this is a general form of calculating T1obs. If R1f=R1m, R1minus=R1f so that T1obs=1/R1f
     T1obs  = mati.Physics.SIRqMTT1obs([R1f'; pmf'; kmf'; Sf'; Mfinf'; R1m'; Sm'], fitpars.model) ; 

    %% output results
    fitout.mapLabels = [fitout.mapLabels, "T1obs"] ; 
    fitout.mapUnits = [fitout.mapUnits, "sec"] ; 
    fitout.T1obs = single(fitout.data.mask) ; 
    fitout.T1obs(fitout.data.mask) = T1obs ; 

end
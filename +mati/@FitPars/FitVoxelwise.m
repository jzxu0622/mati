function out = FitVoxelwise(out, data, fitpars)
%% mati.FitPars.FitNLLScpu to perform non-linear least square data fitting using cpu with parallel computing (parfor) 
% INPUTS:
%       out: fitting output structuret
%       data: MATI ImageData object
%       fitpars: FitPars object
% OUTPUTS:
%       out: fitted result structure
% -------------------------------------------------------------------------------------------------------------------------
% Author: Junzhong Xu
%
% -------------------------------------------------------------------------------------------------------------------------
    
    %  pixel-wise resnorm and exitflag
    out.resnorm = zeros([data.Nx, data.Ny, data.Nz]) ; out.exitflag = false([data.Nx, data.Ny, data.Nz]) ; 
    % ------------------ preparation for parallel computing -------------------
    if any(strcmpi(fitpars.fitopts.flag.parfor,{'y','yes'}))
        poolobj = gcp ;  Ncore = poolobj.NumWorkers ; 
    else
        Ncore = 0 ; 
    end
    if any(strcmpi(fitpars.fitopts.flag.multistart,{'y','yes'}))  
        NumStarts = fitpars.fitopts.NumStarts ; 
    else
        NumStarts = 1 ; 
    end
    % calculate voxels with the mask
    [row, col, slice]=ind2sub(size(data.mask),find(data.mask>0)) ;     Npixel = length(row) ; 
    parmap1d = cell([Npixel,1]) ;     resnormmap1d = zeros([Npixel,1]) ; exitflag1d = zeros([Npixel,1]) ; 
    % prepare parfor
    if any(strcmpi(fitpars.fitopts.flag.parfor,{'y','yes'}))  % copy data and fitpars to all workers to save communication time
        parData = parallel.pool.Constant(data) ; 
        parFitPars = parallel.pool.Constant(fitpars) ; 
    else    % if no parfor, define variables for code consistency
        parData.Value = data ; 
        parFitPars.Value = fitpars ; 
    end
    % ---------------------------------- fitting ------------------------------------ 
    parfor (npixel = 1:Npixel, Ncore)
    % for npixel=1:Npixel         % debugging purpose
        nx = row(npixel) ; ny = col(npixel) ; nz = slice(npixel) ; 
        signal = squeeze(parData.Value.img(nx,ny,nz,:)) ; 
        % noise sigma
        if isempty(parData.Value.sigma) || isscalar(parData.Value.sigma)
            sigma = parData.Value.sigma ; 
        else
            sigma = parData.Value.sigma(nx,ny,nz) ; 
        end
        % fitting
        try
           [x, resnorm] = run_optimization(parFitPars.Value, signal, sigma, NumStarts) ; 
        catch
            warning('Fitting in the npixel=%d (%d,%d,%d) went wrong. Set all zeros for output parameters ...', npixel, nx, ny, nz)
            x = zeros([parFitPars.Value.model.NumParms,1]) ; resnorm = 0 ; 
            exitflag1d(npixel) = true ; 
        end
        % save fitting results
        parmap1d{npixel}  = x ; resnormmap1d(npixel) = resnorm ; 
    end % end of parfor loop

    % -------------------------------- output results ---------------------------------------------
    for npixel = 1:Npixel
        switch fitpars.fitopts.fittingMethod
            case {'normal','general','nls','nlls','nllsq'}       % normal/general fitting methods, i.e., minimize ObjectiveFcn 
                for n=1:length(out.mapLabels)
                    out.(out.mapLabels(n))(row(npixel),col(npixel),slice(npixel)) = parmap1d{npixel}(n) ; 
                end
            case 'special'
                out.parms{row(npixel),col(npixel),slice(npixel)} = parmap1d{npixel} ; 
        end
        out.resnorm(row(npixel),col(npixel),slice(npixel)) = resnormmap1d(npixel) ; 
        out.exitflag(row(npixel),col(npixel),slice(npixel)) = exitflag1d(npixel) ; 
    end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function  [x, resnorm] = run_optimization(this,signal, sigma, NumStarts) 
% run optimization 
    switch this.fitopts.fittingMethod
        case {'normal','general','nls','nlls','nllsq'}       % normal/general fitting methods, i.e., minimize ObjectiveFcn 
            % create optimization problem
            switch this.fitopts.solverName
                case {'lsqcurvefit'}         % the simple least-square curve fitting. It actualy calls lsqnonlin() 
                    FcnSignal = @(parms, model)mati.dMRI.NormalizeSignal(model.FcnSignal(parms, model)', model.pulse, this.fitopts, true)' ;     % normalized in the same way as the acquired data
                    problem = createOptimProblem('lsqcurvefit','x0',this.fitopts.x0,'objective',FcnSignal,'lb',this.fitopts.lb,'ub',this.fitopts.ub,'xdata',this.model,'ydata',double(signal),'options',this.fitopts.options);
                case {'lsqnonlin'}
                    ObjectiveFcn = @(parms)mati.FitPars.ObjectiveFcn(parms, this, signal, sigma) ; 
                    problem = createOptimProblem(this.fitopts.solverName,'x0',this.fitopts.x0,'objective',ObjectiveFcn,'lb',this.fitopts.lb,'ub',this.fitopts.ub,'options',this.fitopts.options);
                case {'fmincon'}
                    ObjectiveFcn = @(parms)mati.FitPars.ObjectiveFcn(parms, this, signal, sigma) ; 
                    problem = createOptimProblem(this.fitopts.solverName,'x0',this.fitopts.x0,'objective',ObjectiveFcn,'lb',this.fitopts.lb,'ub',this.fitopts.ub,'Aeq',this.fitopts.Aeq,'beq',this.fitopts.beq,'Aineq',this.fitopts.Aineq,'beq',this.fitopts.beq,'nonlcon',this.fitopts.nonlcon,'options',this.fitopts.options);
            end
            ms = MultiStart('UseParallel',false,'Display','off') ; 
            [x, resnorm] = run(ms,problem,NumStarts) ;    
        case 'special'          % special fitting method required by individual models
            [x, resnorm] = feval(this.fitopts.FitFcn, this, signal, sigma) ; 
    end
end



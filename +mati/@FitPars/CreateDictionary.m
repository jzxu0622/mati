function dictionary = CreateDictionary(this, model)
%% mati.FitPars.CreateDictionary to create a dictionary for data fitting
% INPUTS:
%       this: a mati.FitPars object
%       model: a mati.SignalModel object
% OUTPUTS:
%       dictionary: a struct that contains signal dictionary and each parameter dictionary. All are in the same order
% -------------------------------------------------------------------------------------------------------------------------

    % calculate signal dictionary. The signals are normalized in the same way as the acquired data (see mati.dMRI.NormalizeSignal). A large dictionary is calculated in blocks along the last parameter to limit memory usage. This does not change the results
    parms = this.fitopts.dictionary.parms ; 
    Nlast = numel(parms{end}) ;                                                      % # of values of the last parameter
    Ncomb = prod(cellfun(@numel, parms(1:end-1))) ;                    % # of combinations of all other parameters
    Nblock = max(1, floor(1e6 / Ncomb)) ;                                    % # of values of the last parameter in each block
    if Nblock >= Nlast
        dictionary.signal = single(mati.dMRI.NormalizeSignal(feval(this.model.FcnSignal, parms, model)', model.pulse, this.fitopts, true)) ; 
    else
        for n = 1:Nblock:Nlast
            parmsBlock = parms ; parmsBlock{end} = parms{end}(n:min(n+Nblock-1, Nlast)) ; 
            tmp = single(mati.dMRI.NormalizeSignal(feval(this.model.FcnSignal, parmsBlock, model)', model.pulse, this.fitopts, true)) ; 
            if n == 1, dictionary.signal = zeros([Ncomb*Nlast, size(tmp,2)], 'single') ; end
            dictionary.signal((n-1)*Ncomb+(1:size(tmp,1)), :) = tmp ; 
        end
        clear tmp
    end
    
    % calculate individual parameter dictionaries for fast indexing. The number of parameters can be any positive integer
    par = cell(size(parms)) ; 
    str1 = 'par{1}' ; str2 = 'parms{1}(:)' ; 
    for n = 2:length(this.fitopts.dictionary.parms)
        str1 = [str1, sprintf(', par{%d}',n)] ; 
        str2 = [str2, sprintf(', parms{%d}(:)',n)] ; 
    end
    % ndgrid
    eval(sprintf('[%s]=ndgrid(%s) ; ',str1, str2)) ; 
    % assign individual parameter dictionary
    for n=1:this.model.NumParms
        dictionary.(this.model.parmsLabels(n)) = single(par{n}(:)) ; 
    end

    dictionary.parmsLabels = this.model.parmsLabels ; 

end % End of function CreateDictionary 



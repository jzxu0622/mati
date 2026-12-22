function out = Signal_EXCHANGE_vin_d_Dex_kin( parms, model )
%% Model including both diffusion and water exchange with all five parameters with model parms = [vin, d, Dex, Din, kin]
% INPUTS
%       parms: Input parameters. 
%               [option#1]: a cell array {vin, d, Dex, kin} and will
%               perform ndgrid(vin,d, Dex, kin) to get all combinations of vin,d, Dex, Din, and kin
%               [option#2]: a 4xN numeric array. Necessary for data fitting. !!!! Note: rows are varying pulse parameters; columns are varying structure parms !!!
%       model: signal model
% OUTPUTS
%       out:  calculated dMRI signal
% -------------------------------------------------------------------------------------------------------------------------
% NOTES: 
%       1. Rows are varying pulse parameters; columns are varying structual parms
%       2. Make sure pulse (column vector) .* parms (row vector) to match dimensions, e.g., b(column) .* Dex (row)
% -------------------------------------------------------------------------------------------------------------------------

    %% check inputs
    if ~strcmp(model.structure.modelName, 'EXCHANGE_vin_d_Dex_kin'), error('%s: The input structure.ModelName is not ''EXCHANGE_vin_d_Dex_kin''',mfilename) ; end
    if ~ismember(model.structure.geometry, {'plane','cylinder','sphere'})
        error('%s: The input structure.geometry must be plane, cylinder, or sphere geometry',mfilename) ; 
    end
    if iscell(parms)            % input cell array
        for n = 1:length(parms)
            if ~isnumeric(parms{n}), error('%s: The input parms\{%d\} should be numeric',mfilename,n); end     
        end
        if length(parms) ~= 4, error('%s: The input parms should take four (vin, d, Dex, kin) parameters',mfilename) ; end
        % set up parms dimensions
        vin = parms{1}(:) ; d = parms{2}(:) ; Dex = parms{3}(:) ; kin = parms{4}(:) ; 
        [vin, d, Dex, kin] = ndgrid(vin, d, Dex, kin) ; 
        vin = vin(:)' ; d = d(:)' ; Dex = Dex(:)' ; kin = kin(:)' ; 
    elseif isnumeric(parms)    % input matrix
        if size(parms,1) ~= 4, error('%s: The input parms should be a 4 x N numetric array', mfilename) ; end
        vin = parms(1,:) ;         d = parms(2,:) ;         Dex = parms(3,:) ;         kin = parms(4,:) ; 
        [vin, d, Dex, kin] = ndgrid(vin, d, Dex, kin) ; 
        vin = vin(:)' ; d = d(:)' ; Dex = Dex(:)' ; kin = kin(:)' ; 
    else
        error('%s: The input parms should be either a cell array or a 4xN numetric array',mfilename) ;
    end
    
    %% calculation  
    % set Din the same dimension
    Din = ones(size(d))*model.structure.Din; %repmat(model.structure.Din, [1, size(parms,2)]) ;
    r=d./2;
    t1=(0.75*r).^2./(2*Din);
    t2=(4/3*r).^2./(2*Din);
    tauin=1./kin;
    pro=t2./(t2+tauin-t1);
    pro(isinf(pro)|isnan(pro))=0;
    pro(pro>1)=1;
    kexm=vin.*kin./(1-vin);
    kexm(isinf(kexm)|isnan(kexm))=0;
    mask_PGSE=repmat(model.pulse.n==0, [1, size(d,2)]);
    mask_OGSE_n_1=repmat(model.pulse.n==1, [1, size(d,2)]);
    mask_OGSE_n_2=repmat(model.pulse.n==2, [1, size(d,2)]);
    mask_b0 = repmat(model.pulse.b<1e-4,[1, size(d,2)]) ; 
%
    imp_structure=model.structure;
    imp_structure.modelName = 'IMPULSED_vin_d_Dex';
    imp_model = mati.IMPULSED(imp_structure, model.pulse) ; 
    E = mati.Physics.RestrictedDWISignal([d(:)'; Din(:)'], imp_model);
    ADCr = -log(E)./model.pulse.b;
    % PGSE
    tg=model.pulse.TE;
 %  two-mode pattern
     Dinh=vin.*ADCr+(1-vin).*Dex;
     Din_star=-1*log((1-pro).*exp(-model.pulse.b.*ADCr)+pro.*exp(-model.pulse.b.*Dinh))./model.pulse.b;
%
    a=2.39;
    c1=0;
    c2=0.83;
    c3=2.88;
    kinm=kin.*(1+a*(model.pulse.b.*d.^2./tauin).^c1.*(d.^2./Din./tauin).^c2.*(vin).^c3);
    Ain=kinm+model.pulse.b./tg.*Din_star;
    Aex=kexm+model.pulse.b./tg.*Dex;
    [ M_in, M_ex ] = mati.EXCHANGE.generalSolution_blochEQ( Ain,Aex,kinm,kexm,vin,1-vin,tg );
    signal_PGSE=(M_in+M_ex).*mask_PGSE;
    signal_PGSE(mask_PGSE & mask_b0)=1 ; % correct for b=0 signals
%
    a=2.35;
    c1=0.045;
    c2=0.58;
    c3=3.00;
    kinm=kin.*(1+a*(model.pulse.b.*d.^2./tauin).^c1.*(d.^2./Din./tauin).^c2.*(vin).^c3);
    Ain=kinm+model.pulse.b./tg.*Din_star;
    Aex=kexm+model.pulse.b./tg.*Dex;
    [ M_in, M_ex ] = mati.EXCHANGE.generalSolution_blochEQ( Ain,Aex,kinm,kexm,vin,1-vin,tg );
    signal_OGSE_n_1=(M_in+M_ex).*mask_OGSE_n_1;
    signal_OGSE_n_1(mask_OGSE_n_1 & mask_b0)=1 ; % correct for b=0 signals       
%
    a=1.70;
    c1=0.12;
    c2=0.48;
    c3=3.00;
    kinm=kin.*(1+a*(model.pulse.b.*d.^2./tauin).^c1.*(d.^2./Din./tauin).^c2.*(vin).^c3);
    Ain=kinm+model.pulse.b./tg.*Din_star;
    Aex=kexm+model.pulse.b./tg.*Dex;
    [ M_in, M_ex ] = mati.EXCHANGE.generalSolution_blochEQ( Ain,Aex,kinm,kexm,vin,1-vin,tg );
    signal_OGSE_n_2=(M_in+M_ex).*mask_OGSE_n_2;
    signal_OGSE_n_2(mask_OGSE_n_2 & mask_b0)=2 ; % correct for b=0 signals   

    signal_OGSE_n_2(isnan(signal_OGSE_n_2)|isinf(signal_OGSE_n_2))=0;
    signal_OGSE_n_1(isnan(signal_OGSE_n_1)|isinf(signal_OGSE_n_1))=0;
    signal_PGSE(isnan(signal_PGSE)|isinf(signal_PGSE))=0;
    out=signal_PGSE+signal_OGSE_n_1+signal_OGSE_n_2;
    out(mask_b0)=1;

end % End of function Signal_exchange_vin_d_Dex_kin

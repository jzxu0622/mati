function fitOut = PostProcess_SMT(fitOut, ~)
%% post-process SMT fitOut to calculate Dex_perp and MDex 

    % extra-neurite perpendicular diffusivity
    fitOut.RDex = (1-fitOut.vax).*fitOut.Dax ; 

    % extra-neurite mean diffusivity
    fitOut.MDex = (fitOut.RDex + fitOut.RDex + fitOut.Dax)/3 ; 

end
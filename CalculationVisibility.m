% CALCULATIONVISIBILITY  Combine per-Fock-sector probabilities with SPDC rates.
%   Takes the pc_NN coincidence-probability arrays produced by
%   ExperimentSimulation_Tomos (which must already be in the workspace),
%   multiplies them by the Sagnac-source emission rates and the measurement
%   time, sums all multi-pair-emission contributions, and reports the raw and
%   background-subtracted visibility V together with its propagated
%   uncertainty for both the 2-source and 3-source (heralded) configurations.
%
%   Run this AFTER ExperimentSimulation_Tomos has populated the workspace.

clc; close all;
%%% PHOTON RATES FOR TWO SOURCES
    syms gamma n
    p = (1-gamma^2)*gamma^(2*n);

    f = 80.9*10^6;
    meas_time_2sourses = 2*3600;
    meas_time_3sources = meas_time_2sourses*1.5;

    gamma_2sources = 0.058;
    gamma_3sources = 0.072;

    index_2sources = 1;
    index_3sources = 1;

    r_2sources = [2087.73 1513.46 1342.34 1181.41 1030.68 890.16 759.87 530.043 341.323 193.837;
                  10.6601 6.57463 5.49036 4.53208 3.69207 2.96262 2.336 1.36022 0.702536 0.300508
                  0.0544311 0.0285609 0.0224563 0.0173857 0.0132256 0.00986014 0.00718133 0.00349064 0.00144601 0.00046588;];
    r_3sources = [640.533 529.976 432.694 347.904 274.807 248.661 224.2 201.382;
                  13.0317 10.1093 7.7042 5.75268 4.19502 3.66959 3.19477 2.76728;
                  0.265129 0.192837 0.137175 0.0951222 0.0640386 0.0541535 0.0455237 0.0380265];


    %%%% FOUR-PHOTON EMISSION FROM BOTH SOURCES
    
        %%%%% One emission from each source 
        p_11_sym = p^2;
        r_11 = f*double(subs(p_11_sym,[gamma n],[gamma_2sources 1]));

        Nc_11 = meas_time_2sourses*r_11*pc_11;

        %%%%% Two emissions from one source
        r_20 = r_11;
        r_02 = r_20;

        Nc_20 = meas_time_2sourses*r_20*pc_20;
        Nc_02 = meas_time_2sourses*r_02*pc_02;
    
    %%%% SIX-PHOTON EMISSION FROM BOTH SOURCES

        %%%%% One emission + two emissions
        p_21_sym = subs(p,[gamma n],[gamma_2sources 1])*subs(p,[gamma n],[gamma_2sources 2]);
        r_21 = f*double(p_21_sym);

        r_12 = r_21;

        Nc_21 = meas_time_2sourses*r_21*pc_21;
        Nc_12 = meas_time_2sourses*r_12*pc_12;
    
        %%%%% Three emissions from one source
        r_30 = r_21;
        r_03 = r_30;
        
        Nc_30 = meas_time_2sourses*r_30*pc_30;
        Nc_03 = meas_time_2sourses*r_03*pc_03;

    %%%% EIGHT-PHOTON EMISSION FROM BOTH SOURCES

        %%%% two emissions from each source
        p_22_sym = subs(p,[gamma n],[gamma_2sources 2])*subs(p,[gamma n],[gamma_2sources 2]);
        r_22 = f*double(p_22_sym);

        Nc_22 = meas_time_2sourses*r_22*pc_22;
    
        %%%% One emission + three emissions
        r_13 = r_22;
        r_31 = r_13;
        
        Nc_13 = meas_time_2sourses*r_13*pc_13;
        Nc_31 = meas_time_2sourses*r_31*pc_31;

        %%%% Four emissions from one source
        r_40 = r_22;
        r_04 = r_40;

        Nc_40 = meas_time_2sourses*r_40*pc_40;
        Nc_04 = meas_time_2sourses*r_04*pc_04;

%%% TOTAL COINCIDENCES

    %Nc_2sources = Nc_11 + Nc_20 + Nc_02 + Nc_12 + Nc_21 + Nc_30 + Nc_03;
    Nc_2sources = Nc_11 + Nc_20 + Nc_02 + Nc_12 + Nc_21 + Nc_30 + Nc_03 + Nc_22 + Nc_13 + Nc_31 + Nc_40 + Nc_04;
    err_vec = sqrt(Nc_2sources);

    figure()
    errorbar(phi,Nc_2sources,err_vec,'.')
    xlabel('\phi_{coll} (rad)')
    ylabel('Coinc.')

    V_2sources = 100*(max(Nc_2sources)-min(Nc_2sources))/(max(Nc_2sources)+min(Nc_2sources));
    sigma2 = 4*min(Nc_2sources)*max(Nc_2sources)*(min(Nc_2sources)+max(Nc_2sources))/(min(Nc_2sources)+max(Nc_2sources))^4;
    err_V_2sources = 100*sqrt(sigma2);

%%% TWO PHOTON-SOURCE: MULTI-EMISSION CORRECTION

% Correction of the coincidences by blocking two of the input modes corresponding to one source:

    % When blocking the external modes (unentangled source), the occupation lists giving 4-fold contributions are R = (0,2,2,0), R = (0,3,3,0), and R = (0,4,4,0):
    
    Nc_back_ext = Nc_02 + Nc_03 + Nc_04;
    
    % When blocking the internal modes (entangled source), the occupation lists giving 4-fold contributions are R = (2,0,0,2), R = (3,0,0,3), and R = (4,0,0,4):
    
    Nc_back_int = Nc_20 + Nc_30 + Nc_40;

    %%% background-subtracted coincidences

    Nc_2sources_backsub = Nc_2sources - Nc_back_ext - Nc_back_int;
    err_vec_backsub = sqrt(Nc_2sources + Nc_back_ext + Nc_back_int);

    figure()
    errorbar(phi,Nc_2sources_backsub,err_vec_backsub,'.')
    xlabel('\phi_{coll} (rad)')
    ylabel('Coinc.')

    V_2sources_backsub = 100*(max(Nc_2sources_backsub)-min(Nc_2sources_backsub))/(max(Nc_2sources_backsub)+min(Nc_2sources_backsub));
    %sigma3 = 4*((max(Nc_2sources) + Nc_back_ext(1) + Nc_back_int(1))*min(Nc_2sources_backsub)^2 + (min(Nc_2sources) + Nc_back_ext(1) + Nc_back_int(1))*max(Nc_2sources_backsub)^2 )/(min(Nc_2sources)+max(Nc_2sources))^4;
    sigma2_backsub = max(Nc_2sources)*((max(Nc_2sources_backsub)+min(Nc_2sources_backsub)-(max(Nc_2sources)-min(Nc_2sources)))/(max(Nc_2sources_backsub)+min(Nc_2sources_backsub))^2)^2   +   min(Nc_2sources)*((max(Nc_2sources_backsub)+min(Nc_2sources_backsub)+(max(Nc_2sources)-min(Nc_2sources)))/(max(Nc_2sources_backsub)+min(Nc_2sources_backsub))^2)^2  +  (Nc_back_int(1)+Nc_back_ext(1))*(2*(max(Nc_2sources)-min(Nc_2sources))/(max(Nc_2sources_backsub)+min(Nc_2sources_backsub))^2)^2;
    err_V_2sources_backsub = 100*sqrt(sigma2_backsub);
%%
%%% THREE PHOTON-SOURCE (HERALDING)
%%% PHOTON RATES FOR THREE SOURCES (from Mathematica notebook "MultiPhotonRates.nb")    

    %%%% SIX-PHOTON EMISSION FROM BOTH SOURCES
    p_111_sym = subs(p,[gamma n],[gamma_3sources 1])^3;
    r_111 = f*double(p_111_sym);
    
    Nc_111 = meas_time_3sources*r_111*pc_111;

    %%%% EIGHT-PHOTON EMISSION FROM BOTH SOURCES
    p_121_sym = subs(p,[gamma n],[gamma_3sources 1])^2*subs(p,[gamma n],[gamma_3sources 2]);
    r_121 = f*double(p_121_sym);

    r_211 = r_121;
    r_112 = r_121;
    r_202 = r_121;

    Nc_121 = meas_time_3sources*r_121*pc_121;

    Nc_211 = meas_time_3sources*r_211*pc_211;

    Nc_112 = meas_time_3sources*r_112*pc_112;

    Nc_202 = meas_time_3sources*r_202*pc_202;
    

    %%%% TEN-PHOTON EMISSION FROM BOTH SOURCES
    p_221_sym = subs(p,[gamma n],[gamma_3sources 1])*subs(p,[gamma n],[gamma_3sources 2])^2;
    r_221 = f*double(p_221_sym);
    
    
    r_212 = r_221;
    r_122 = r_221;
    r_311 = r_221;
    r_131 = r_221;
    r_113 = r_221;
    r_302 = r_221;
    r_203 = r_221;

    Nc_221 = meas_time_3sources*r_221*pc_221;

    Nc_212 = meas_time_3sources*r_212*pc_212;

    Nc_122 = meas_time_3sources*r_122*pc_122;

    Nc_311 = meas_time_3sources*r_311*pc_311;
    
    Nc_131 = meas_time_3sources*r_131*pc_131;

    Nc_113 = meas_time_3sources*r_113*pc_113;

    Nc_302 = meas_time_3sources*r_302*pc_302;

    Nc_203 = meas_time_3sources*r_203*pc_203;
    

%%% TOTAL COINCIDENCES

    Nc_3sources = Nc_111 + Nc_121 + Nc_211 + Nc_112 + Nc_202 + Nc_221 + Nc_212 + Nc_122 + Nc_311 + Nc_131 + Nc_113 +...
        Nc_302 + Nc_203;

    err_vec_Herald = sqrt(Nc_3sources);

    figure()
    errorbar(phi,Nc_3sources,err_vec_Herald,'.')
    xlabel('\phi_{coll} (rad)')
    ylabel('Coinc.')

    V_3sources = 100*(max(Nc_3sources)-min(Nc_3sources))/(max(Nc_3sources)+min(Nc_3sources));
    sigma3 = 4*min(Nc_3sources)*max(Nc_3sources)*(min(Nc_3sources)+max(Nc_3sources))/(min(Nc_3sources)+max(Nc_3sources))^4;
    err_V_3sources = 100*sqrt(sigma3);

%%% THREE PHOTON-SOURCE: MULTI-EMISSION CORRECTION

% Correction of the coincidences by blocking the two input central modes corresponding to the source of entangled 
% photons: the detection of 4-fold coincidences in this case represents the contribution of multi-pair emissions
    
    % When blocking the internal modes (entangled source), the occupation lists giving 4-fold contributions are R = (2,0,0,2), R = (3,0,0,2), and R = (2,0,0,3):
    
    Nc_back_3sources = Nc_202 + Nc_302 + Nc_203;

    %%% background-subtracted coincidences

    Nc_3sources_backsub = Nc_3sources - Nc_back_3sources;
    err_vec_3sources_backsub = sqrt(Nc_3sources + Nc_back_3sources);

    figure()
    errorbar(phi,Nc_3sources_backsub,err_vec_3sources_backsub,'.')
    xlabel('\phi_{coll} (rad)')
    ylabel('Coinc.')

    max(Nc_3sources_backsub)
    max(err_vec_3sources_backsub)
    min(Nc_3sources_backsub)
    min(err_vec_3sources_backsub)

    V_3sources_backsub = 100*(max(Nc_3sources_backsub)-min(Nc_3sources_backsub))/(max(Nc_3sources_backsub)+min(Nc_3sources_backsub))
    sigma3_backsub = max(Nc_3sources)*((max(Nc_3sources_backsub)+min(Nc_3sources_backsub)-(max(Nc_3sources)-min(Nc_3sources)))/(max(Nc_3sources_backsub)+min(Nc_3sources_backsub))^2)^2   +   min(Nc_3sources)*((max(Nc_3sources_backsub)+min(Nc_3sources_backsub)+(max(Nc_3sources)-min(Nc_3sources)))/(max(Nc_3sources_backsub)+min(Nc_3sources_backsub))^2)^2  +  Nc_back_3sources(1)*(2*(max(Nc_3sources)-min(Nc_3sources))/(max(Nc_3sources_backsub)+min(Nc_3sources_backsub))^2)^2;
    err_V_3sources_backsub = 100*sqrt(sigma3_backsub)
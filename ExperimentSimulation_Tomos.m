% EXPERIMENTSIMULATION_TOMOS  Full lossy four-photon experiment simulation.
%   Sums contributions from all relevant SPDC emission patterns (R_10, R_01,
%   R_11, R_20, R_02, R_21, R_12, R_30, R_03), weights each by the squeezing-
%   parameter-dependent emission rate, multiplies by the measurement time, and
%   fits a + b*cos(c*phi + d) to extract two-source visibilities (with and
%   without per-arm tomography stages, with and without background subtraction).
%   Slowest script in the repository — expect hours for n_point >= 30.
%
%   Requires Curve Fitting and Symbolic Math toolboxes in addition to the
%   Parallel Computing toolbox.
%
%   See also CoincCollectiveInt_Tomos, CalculationVisibility, ParametersEstimation.

clearvars; close all;
clc;

%% Input parameters
addpath(genpath(fileparts(mfilename('fullpath'))));
%%% eta_in takes into account the signal/idler collection efficiency and
%%% the unitary input losses
eta_source = [0.464462/0.725, 0.404663/0.725, 0.447424/0.8, 0.512735/0.8]*1;
eta_in = [0.88 0.88 0.88 0.88];
eta_in = eta_source.*eta_in;

eta_out = [0.84 0.76 0.85 0.845];
eta_detection = [0.75 0.75 0.75 0.75];
eta_out_coupling = 0.8;
eta_detection_tot = eta_detection*eta_out_coupling;

eta_out = eta_out.*eta_detection;  % include detection efficiency already in the unitary

%%% from optimization algorithm
%eta_in = [0.5769 0.6120 0.4502 0.7977];
%eta_out = [0.5603 0.5564 0.4649 0.6032];
eta_in = [0.544155911771231	0.577138683738720	0.503386985528693	0.710700999137971];
eta_out = [0.603447435339883	0.560596019760492	0.472838713318864	0.639703535301529];
nu_bs = [0.423709211513401	0.418066456678482];
eta_in = [0.410975	0.639389	0.4	0.8];
eta_out = [0.633553	0.638745	0.497303	0.631929];
nu_bs = [0.51018	0.45];

nu_tomos = [0.5 0.5 0.5 0.5];

meas_time = 60;              %measurement time
scans = 20;
scans_backround = 8;

entangledState = 'psi_plus';
phi_min = -pi/2;
phi_max = 5*pi/2;
n_point = 30;

phi = linspace(phi_min,phi_max,n_point);

%%% Photon rates
syms gamma n
%pSagnac2 = (1-(1-eta_source(1)^n))*(1-(1-eta_source(4)^n))*(1-gamma^2)*gamma^(2*n);
%pSagnac1 = (1-(1-eta_source(2)^n))*(1-(1-eta_source(3)^n))*(n+1)*((1-gamma^2)^2)*gamma^(2*n);
pSagnac2 = (1-gamma^2)*gamma^(2*n);
pSagnac1 = ((1-0.5*gamma^2)^2)*gamma^(2*n);

f = 80.9*10^6;
% Tau from DetectorModel
tau1 = 0.0594425;
tau2 = 0.052992;
% Power used
p1 = 0.175786;
p2 = 0.172;
% Squeezing parameters
gamma1 = sqrt(p1*tau1);
gamma2 = sqrt(p2*tau2);

%% TWO PHOTON-SOURCE 

%%% TRANSITION PROBABILITIES

    %%%% TWO-PHOTON EMISSION FROM ONE SOURCE
    
        %%%%% One emission from one source 
        R_10 = [1 0 0 1];
        R_01 = [0 1 1 0];
        
        [pc_10,pc_fourFolds10,pc_threeFoldsN10,pc_threeFolds10,pc_twoFoldsN10,pc_twoFolds10] = CoincCollectiveInt_Tomos(R_10,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        %title('R_{10} Lossy 4-fold coincidences')
        [pc_01, pc_fourFolds01,pc_threeFoldsN01,pc_threeFolds01,pc_twoFoldsN01,pc_twoFolds01] = CoincCollectiveInt_Tomos(R_01,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        %title('R_{01} Lossy 4-fold coincidences')

    %%%% FOUR-PHOTON EMISSION FROM BOTH SOURCES
    
        %%%%% One emission from each source 
        R_11 = [1 1 1 1];
    
    %     CoincCollectiveInt(R_11,phi_min,phi_max,n_point);
    %     title('R_{11} Lossless 4-fold coincidences')
        
        [pc_11,pc_fourFolds11,pc_threeFoldsN11,pc_threeFolds11,pc_twoFoldsN11,pc_twoFolds11] = CoincCollectiveInt_Tomos(R_11,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        %title('R_{11} Lossy 4-fold coincidences')
    
        %%%%% Two emissions from one source
        R_20 = [2 0 0 2];
        R_02 = [0 2 2 0];
    
        [pc_20,pc_fourFolds20,pc_threeFoldsN20,pc_threeFolds20,pc_twoFoldsN20,pc_twoFolds20] = CoincCollectiveInt_Tomos(R_20,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        %title('R_{20} Lossy 4-fold coincidences')
    
        %pc_02 = CoincCollectiveInt_losses(R_02,phi_min,phi_max,eta_in,eta_out,n_point);
        %title('R_{02} Lossy 4-fold coincidences')
        [pc_02,pc_fourFolds02,pc_threeFoldsN02,pc_threeFolds02,pc_twoFoldsN02,pc_twoFolds02] = CoincCollectiveInt_Tomos(R_02,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        %title('R_{02} Lossy 4-fold coincidences')
    
    %%%% SIX-PHOTON EMISSION FROM BOTH SOURCES
    
        %%%%% One emission + two emissions
        R_21 = [2 1 1 2];
        R_12 = [1 2 2 1];
    
        [pc_21,pc_fourFolds21,pc_threeFoldsN21,pc_threeFolds21,pc_twoFoldsN21,pc_twoFolds21] = CoincCollectiveInt_Tomos(R_21,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        %title('R_{21} Lossy 4-fold coincidences')
    
        [pc_12,pc_fourFolds12,pc_threeFoldsN12,pc_threeFolds12,pc_twoFoldsN12,pc_twoFolds12] = CoincCollectiveInt_Tomos(R_12,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        %title('R_{12} Lossy 4-fold coincidences')
    
        %%%%% Three emissions from one source
        R_30 = [3 0 0 3];
        R_03 = [0 3 3 0];
    
        [pc_30,pc_fourFolds30,pc_threeFoldsN30,pc_threeFolds30,pc_twoFoldsN30,pc_twoFolds30] = CoincCollectiveInt_Tomos(R_30,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        %title('R_{30} Lossy 4-fold coincidences')
    
        %[pc_fourFolds03,pc_threeFoldsN03,pc_threeFolds03,pc_twoFoldsN03,pc_twoFolds03] = CoincCollectiveInt_losseskFold(R_03,phi_min,phi_max,eta_in,eta_out,n_point);
        %title('R_{03} Lossy 4-fold coincidences')
        [pc_03,pc_fourFolds03,pc_threeFoldsN03,pc_threeFolds03,pc_twoFoldsN03,pc_twoFolds03] = CoincCollectiveInt_Tomos(R_03,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        %title('R_{03} Lossy 4-fold coincidences')
    
    %%%% EIGHT-PHOTON EMISSION FROM BOTH SOURCES
        
        % %%%%% two emission + two emissions
        % R_22 = [2 2 2 2];
        % 
        % [pc_22,pc_fourFolds22,pc_threeFoldsN22,pc_threeFolds22,pc_twoFoldsN22,pc_twoFolds22] = CoincCollectiveInt_Tomos(R_22,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        % 
        % %%%%% three emission + one emission
        % R_31 = [3 1 1 3];
        % R_13 = [1 3 3 1];
        % 
        % [pc_31,pc_fourFolds31,pc_threeFoldsN31,pc_threeFolds31,pc_twoFoldsN31,pc_twoFolds31] = CoincCollectiveInt_Tomos(R_31,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        % [pc_13,pc_fourFolds13,pc_threeFoldsN13,pc_threeFolds13,pc_twoFoldsN13,pc_twoFolds13] = CoincCollectiveInt_Tomos(R_13,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        % 
        % %%%%% four emissions one source
        % R_40 = [4 0 0 4];
        % R_04 = [0 4 4 0];
        % 
        % [pc_40,pc_fourFolds40,pc_threeFoldsN40,pc_threeFolds40,pc_twoFoldsN40,pc_twoFolds40] = CoincCollectiveInt_Tomos(R_40,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        % [pc_04,pc_fourFolds04,pc_threeFoldsN04,pc_threeFolds04,pc_twoFoldsN04,pc_twoFolds04] = CoincCollectiveInt_Tomos(R_04,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);


%%    PHOTON RATES FOR TWO SOURCES

    %%%% TWO-PHOTON EMISSION FROM ONE SOURCE
    
        %%%%% One emission from one source 
        p_10_sym = subs(pSagnac1,[gamma n],[gamma1 0])*subs(pSagnac2,[gamma n],[gamma2 1]);
        r_10 = f*double(p_10_sym);
        p_01_sym = subs(pSagnac1,[gamma n],[gamma1 1])*subs(pSagnac2,[gamma n],[gamma2 0]);
        r_01 = f*double(p_01_sym);

        twoFolds10 = meas_time*r_10*pc_twoFolds10;
        twoFoldsTomos10 = meas_time*r_10*pc_10(1).TwoFoldsTot;
        twoFoldsN10 = meas_time*r_10*pc_twoFoldsN10;
        twoFoldsNTomos10 = meas_time*r_10*pc_10(1).TwoFoldsNTot;

        twoFolds01 = meas_time*r_01*pc_twoFolds01;
        twoFoldsN01 = meas_time*r_01*pc_twoFoldsN01;
        twoFoldsTomos01 = meas_time*r_01*pc_01(1).TwoFoldsTot;
        twoFoldsNTomos01 = meas_time*r_01*pc_01(1).TwoFoldsNTot;

    %%%% FOUR-PHOTON EMISSION FROM BOTH SOURCES
    
        %%%%% One emission from each source 
        %r_11 = 1342.34;
        p_11_sym = subs(pSagnac1,[gamma n],[gamma1 1])*subs(pSagnac2,[gamma n],[gamma2 1]);
        r_11 = f*double(p_11_sym);        

        fourFolds_11 = meas_time*r_11*pc_fourFolds11;
        fourFoldsTomos11 = meas_time*r_11*pc_11(1).FourFoldsTot;
        fourFoldsNTomos11 = meas_time*r_11*pc_11(1).FourFoldsNTot;
        threeFolds11 = meas_time*r_11*pc_threeFolds11;
        threeFoldsN11 = meas_time*r_11*pc_threeFoldsN11;
        threeFoldsTomos11 = meas_time*r_11*pc_11(1).ThreeFoldsTot;
        threeFoldsNTomos11 = meas_time*r_11*pc_11(1).ThreeFoldsNTot;
        twoFolds11 = meas_time*r_11*pc_twoFolds11;
        twoFoldsN11 = meas_time*r_11*pc_twoFoldsN11;
        twoFoldsTomos11 = meas_time*r_11*pc_11(1).TwoFoldsTot;
        twoFoldsNTomos11 = meas_time*r_11*pc_11(1).TwoFoldsNTot;

        %%%%% Two emissions from one source
        r_20 = f*double(subs(pSagnac1,[gamma n],[gamma1 0])*subs(pSagnac2,[gamma n],[gamma2 2]));
        r_02 = f*double((3/4)*subs(pSagnac1,[gamma n],[gamma1 2])*subs(pSagnac2,[gamma n],[gamma2 0]));

        fourFolds_20 = meas_time*r_20*pc_fourFolds20;
        fourFolds_02 = meas_time*r_02*pc_fourFolds02;

        threeFolds20 = meas_time*r_20*pc_threeFolds20;
        threeFoldsN20 = meas_time*r_20*pc_threeFoldsN20;

        twoFolds20 = meas_time*r_20*pc_twoFolds20;
        twoFoldsN20 = meas_time*r_20*pc_twoFoldsN20;

        threeFolds02 = meas_time*r_02*pc_threeFolds02;
        threeFoldsN02 = meas_time*r_02*pc_threeFoldsN02;

        twoFolds02 = meas_time*r_02*pc_twoFolds02;
        twoFoldsN02 = meas_time*r_02*pc_twoFoldsN02;

        fourFoldsTomos20 = meas_time*r_20*pc_20(1).FourFoldsTot;
        fourFoldsNTomos20 = meas_time*r_20*pc_20(1).FourFoldsNTot;
        fourFoldsTomos02 = meas_time*r_02*pc_02(1).FourFoldsTot;
        fourFoldsNTomos02 = meas_time*r_02*pc_02(1).FourFoldsNTot;

        threeFoldsTomos20 = meas_time*r_20*pc_20(1).ThreeFoldsTot;
        threeFoldsNTomos20 = meas_time*r_20*pc_20(1).ThreeFoldsNTot;
        twoFoldsTomos20 = meas_time*r_20*pc_20(1).TwoFoldsTot;
        twoFoldsNTomos20 = meas_time*r_20*pc_20(1).TwoFoldsNTot;

        threeFoldsTomos02 = meas_time*r_02*pc_02(1).ThreeFoldsTot;
        threeFoldsNTomos02 = meas_time*r_02*pc_02(1).ThreeFoldsNTot;
        twoFoldsTomos02 = meas_time*r_02*pc_02(1).TwoFoldsTot;
        twoFoldsNTomos02 = meas_time*r_02*pc_02(1).TwoFoldsNTot;
    
    %%%% SIX-PHOTON EMISSION FROM BOTH SOURCES

        %%%%% One emission + two emissions
        %r_21 = 5.49;
        p_21_sym = subs(pSagnac1,[gamma n],[gamma1 1])*subs(pSagnac2,[gamma n],[gamma2 2]);
        r_21 = f*double(p_21_sym);

        p_12_sym = (3/4)*subs(pSagnac1,[gamma n],[gamma1 2])*subs(pSagnac2,[gamma n],[gamma2 1]);
        r_12 = f*double(p_12_sym);

        fourFolds_21 = meas_time*r_21*pc_fourFolds21;
        fourFolds_12 = meas_time*r_12*pc_fourFolds12;

        threeFolds21 = meas_time*r_21*pc_threeFolds21;
        threeFoldsN21 = meas_time*r_21*pc_threeFoldsN21;
        twoFolds21 = meas_time*r_21*pc_twoFolds21;
        twoFoldsN21 = meas_time*r_21*pc_twoFoldsN21;

        threeFolds12 = meas_time*r_12*pc_threeFolds12;
        threeFoldsN12 = meas_time*r_12*pc_threeFoldsN12;
        twoFolds12 = meas_time*r_12*pc_twoFolds12;
        twoFoldsN12 = meas_time*r_12*pc_twoFoldsN12;

        fourFoldsTomos21 = meas_time*r_21*pc_21(1).FourFoldsTot;
        fourFoldsNTomos21 = meas_time*r_21*pc_21(1).FourFoldsNTot;
        fourFoldsTomos12 = meas_time*r_12*pc_12(1).FourFoldsTot;
        fourFoldsNTomos12 = meas_time*r_12*pc_12(1).FourFoldsNTot;

        threeFoldsTomos21 = meas_time*r_21*pc_21(1).ThreeFoldsTot;
        threeFoldsNTomos21 = meas_time*r_21*pc_21(1).ThreeFoldsNTot;
        twoFoldsTomos21 = meas_time*r_21*pc_21(1).TwoFoldsTot;
        twoFoldsNTomos21 = meas_time*r_21*pc_21(1).TwoFoldsNTot;

        threeFoldsTomos12 = meas_time*r_12*pc_12(1).ThreeFoldsTot;
        threeFoldsNTomos12 = meas_time*r_12*pc_12(1).ThreeFoldsNTot;
        twoFoldsTomos12 = meas_time*r_12*pc_12(1).TwoFoldsTot;
        twoFoldsNTomos12 = meas_time*r_12*pc_12(1).TwoFoldsNTot;
    
        %%%%% Three emissions from one source
        r_30 = f*double(subs(pSagnac2,[gamma n],[gamma2 3])*subs(pSagnac1,[gamma n],[gamma1 0]));
        r_03 = f*double(subs(pSagnac2,[gamma n],[gamma2 0])*(1/2)*subs(pSagnac1,[gamma n],[gamma1 3]));
        
        fourFolds_30 = meas_time*r_30*pc_fourFolds30;
        fourFolds_03 = meas_time*r_03*pc_fourFolds03;

        threeFolds30 = meas_time*r_30*pc_threeFolds30;
        threeFoldsN30 = meas_time*r_30*pc_threeFoldsN30;
        twoFolds30 = meas_time*r_30*pc_twoFolds30;
        twoFoldsN30 = meas_time*r_30*pc_twoFoldsN30;

        threeFolds03 = meas_time*r_03*pc_threeFolds03;
        threeFoldsN03 = meas_time*r_03*pc_threeFoldsN03;
        twoFolds03 = meas_time*r_03*pc_twoFolds03;
        twoFoldsN03 = meas_time*r_03*pc_twoFoldsN03;

        fourFoldsTomos30 = meas_time*r_30*pc_30(1).FourFoldsTot;
        fourFoldsNTomos30 = meas_time*r_30*pc_30(1).FourFoldsNTot;
        fourFoldsTomos03 = meas_time*r_03*pc_03(1).FourFoldsTot;
        fourFoldsNTomos03 = meas_time*r_03*pc_03(1).FourFoldsNTot;

        threeFoldsTomos30 = meas_time*r_30*pc_30(1).ThreeFoldsTot;
        threeFoldsNTomos30 = meas_time*r_30*pc_30(1).ThreeFoldsNTot;
        twoFoldsTomos30 = meas_time*r_30*pc_30(1).TwoFoldsTot;
        twoFoldsNTomos30 = meas_time*r_30*pc_30(1).TwoFoldsNTot;

        threeFoldsTomos03 = meas_time*r_03*pc_03(1).ThreeFoldsTot;
        threeFoldsNTomos03 = meas_time*r_03*pc_03(1).ThreeFoldsNTot;
        twoFoldsTomos03 = meas_time*r_03*pc_03(1).TwoFoldsTot;
        twoFoldsNTomos03 = meas_time*r_03*pc_03(1).TwoFoldsNTot;
%%
    %%%% EIGHT-PHOTON EMISSION FROM BOTH SOURCES

        % %%%% two emissions from each source
        % %r_22 = 0.02246;
        % p_22_sym = subs(pSagnac1,[gamma n],[gamma_sources 2])*subs(pSagnac2,[gamma n],[gamma_sources 2]);
        % r_22 = f*double(p_22_sym);
        % 
        % Nc_22 = meas_time*r_22*pc_fourFolds22;
        % 
        % %%%% One emission + three emissions
        % r_13 = r_22;
        % r_31 = r_13;
        % 
        % Nc_13 = meas_time*r_13*pc_fourFolds13;
        % Nc_31 = meas_time*r_31*pc_fourFolds31;
        % 
        % %%%% Four emissions from one source
        % r_40 = r_22;
        % r_04 = r_40;
        % 
        % Nc_40 = meas_time*r_40*pc_fourFolds40;
        % Nc_04 = meas_time*r_04*pc_fourFolds04;
%%
%%% TOTAL COINCIDENCES

fourFolds = fourFolds_11 + fourFolds_20 + fourFolds_02 + fourFolds_12 + fourFolds_21 + fourFolds_30 + fourFolds_03;
fourFoldsTomos = fourFoldsTomos11 + fourFoldsTomos20 + fourFoldsTomos02 + fourFoldsTomos12 + fourFoldsTomos21 + fourFoldsTomos30 + fourFoldsTomos03;
fourFoldsNTomos = fourFoldsNTomos11 + fourFoldsNTomos20 + fourFoldsNTomos02 + fourFoldsNTomos12 + fourFoldsNTomos21 + fourFoldsNTomos30 + fourFoldsNTomos03;
%Nc_2sources8photons = Nc_11 + Nc_20 + Nc_02 + Nc_12 + Nc_21 + Nc_30 + Nc_03 + Nc_22 + Nc_13 + Nc_31 + Nc_40 + Nc_04;
err_vec = sqrt(fourFolds)/scans;
err_vecTomos = sqrt(fourFoldsTomos)/scans;
err_vecNTomos = sqrt(fourFoldsNTomos)/scans;

if strcmp(entangledState,'psi_plus')
    d = 0;
else
    d = pi;
end

ft = fittype('a + b*cos(c*x+d)');
% fit without tomo-stages
[dataFitFourFolds, gofFitFourFolds, outputFitFourFolds] = fit(phi', fourFolds', ft, 'StartPoint', [mean(fourFolds),std(fourFolds),1,d]);
coeffFourFolds = coeffvalues(dataFitFourFolds);
coeff_uncertFourFolds = confint(dataFitFourFolds,0.67);
predictFourFolds = predint(dataFitFourFolds,phi,0.67,'functional','off');

V_fourFolds = 100*coeffFourFolds(2)/coeffFourFolds(1);
V_uncert_fitFourFolds = 100*sqrt(((coeffFourFolds(2)-coeff_uncertFourFolds(1,2))/coeffFourFolds(1))^2 + (coeffFourFolds(2)*(coeffFourFolds(1)-coeff_uncertFourFolds(1,1))/(coeffFourFolds(1)^2))^2);

minFourFolds = coeffFourFolds(1)+coeffFourFolds(2)*cos(coeffFourFolds(3)*pi+coeffFourFolds(4));
maxFourFolds = coeffFourFolds(1)+coeffFourFolds(2)*cos(coeffFourFolds(3)*0+coeffFourFolds(4));
err_V_fourFolds = 100*sqrt(4*minFourFolds*maxFourFolds/(minFourFolds+maxFourFolds)^3)/scans;

% fit with tomo-stages
[dataFitFourFoldsTomos, gofFitFourFoldsTomos, outputFitFourFoldsTomos] = fit(phi', fourFoldsTomos', ft, 'StartPoint', [mean(fourFoldsTomos),std(fourFoldsTomos),1,d]);
coeffFourFoldsTomos = coeffvalues(dataFitFourFoldsTomos);
coeff_uncertFourFoldsTomos = confint(dataFitFourFoldsTomos,0.67);
predictFourFoldsTomos = predint(dataFitFourFoldsTomos,phi,0.67,'functional','off');

[dataFitFourFoldsNTomos, gofFitFourFoldsNTomos, outputFitFourFoldsNTomos] = fit(phi', fourFoldsNTomos', ft, 'StartPoint', [mean(fourFoldsNTomos),std(fourFoldsNTomos),1,d]);
coeffFourFoldsNTomos = coeffvalues(dataFitFourFoldsNTomos);
coeff_uncertFourFoldsNTomos = confint(dataFitFourFoldsNTomos,0.67);
predictFourFoldsNTomos = predint(dataFitFourFoldsNTomos,phi,0.67,'functional','off');

V_fourFoldsTomos = 100*coeffFourFoldsTomos(2)/coeffFourFoldsTomos(1);
V_uncert_fitFourFoldsTomos = 100*sqrt(((coeffFourFoldsTomos(2)-coeff_uncertFourFoldsTomos(1,2))/coeffFourFoldsTomos(1))^2 + (coeffFourFoldsTomos(2)*(coeffFourFoldsTomos(1)-coeff_uncertFourFoldsTomos(1,1))/(coeffFourFoldsTomos(1)^2))^2);
V_fourFoldsNTomos = 100*coeffFourFoldsNTomos(2)/coeffFourFoldsNTomos(1);
V_uncert_fitFourFoldsNTomos = 100*sqrt(((coeffFourFoldsNTomos(2)-coeff_uncertFourFoldsNTomos(1,2))/coeffFourFoldsNTomos(1))^2 + (coeffFourFoldsNTomos(2)*(coeffFourFoldsNTomos(1)-coeff_uncertFourFoldsNTomos(1,1))/(coeffFourFoldsNTomos(1)^2))^2);

minFourFoldsTomos = coeffFourFoldsTomos(1)+coeffFourFoldsTomos(2)*cos(coeffFourFoldsTomos(3)*pi+coeffFourFoldsTomos(4));
maxFourFoldsTomos = coeffFourFoldsTomos(1)+coeffFourFoldsTomos(2)*cos(coeffFourFoldsTomos(3)*0+coeffFourFoldsTomos(4));
err_V_fourFoldsTomos = 100*sqrt(4*minFourFoldsTomos*maxFourFoldsTomos/(minFourFoldsTomos+maxFourFoldsTomos)^3)/scans;
minFourFoldsNTomos = coeffFourFoldsNTomos(1)+coeffFourFoldsNTomos(2)*cos(coeffFourFoldsNTomos(3)*pi+coeffFourFoldsNTomos(4));
maxFourFoldsNTomos = coeffFourFoldsNTomos(1)+coeffFourFoldsNTomos(2)*cos(coeffFourFoldsNTomos(3)*0+coeffFourFoldsNTomos(4));
err_V_fourFoldsNTomos = 100*sqrt(4*minFourFoldsNTomos*maxFourFoldsNTomos/(minFourFoldsNTomos+maxFourFoldsNTomos)^3)/scans;

dim = [.15 .7 .3 .3];
str = {['C=a+b*cos(c\phi+d), V=', num2str(round(V_fourFolds,2)), '\pm', num2str(round(err_V_fourFolds,3)), ', a=', num2str(round(coeffFourFolds(1),1)), ', b=', num2str(round(coeffFourFolds(2),1)), ', c=', num2str(round(coeffFourFolds(3),2)), ', d=', num2str(round(coeffFourFolds(4),2))]};
strTomos = {['C=a+b*cos(c\phi+d), V=', num2str(round(V_fourFoldsTomos,2)), '\pm', num2str(round(err_V_fourFoldsTomos,3)), ', a=', num2str(round(coeffFourFoldsTomos(1),1)), ', b=', num2str(round(coeffFourFoldsTomos(2),1)), ', c=', num2str(round(coeffFourFoldsTomos(3),2)), ', d=', num2str(round(coeffFourFoldsTomos(4),2))]};
strNTomos = {['C=a+b*cos(c\phi+d), V=', num2str(round(V_fourFoldsNTomos,2)), '\pm', num2str(round(err_V_fourFoldsNTomos,3)), ', a=', num2str(round(coeffFourFoldsNTomos(1),1)), ', b=', num2str(round(coeffFourFoldsNTomos(2),1)), ', c=', num2str(round(coeffFourFoldsNTomos(3),2)), ', d=', num2str(round(coeffFourFoldsNTomos(4),2))]};


figure()
errorbar(phi,fourFoldsTomos,err_vecTomos,'.')
hold on
plot(dataFitFourFoldsTomos,phi,fourFoldsTomos)
%plot(phi,predictFourFoldsNTomos,'m--')
annotation('textbox',dim,'String',strTomos,'FitBoxToText','on');
xlabel('\phi_{coll} (rad)')
ylabel(['Four-fold coinc. Tomos/ ', num2str(meas_time), 's'])
legend({'Data simulated', '','Fit'},...
       'FontSize',8,'Location','northwest')
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})
grid on

figure()
errorbar(phi,fourFoldsNTomos,err_vecNTomos,'.')
hold on
plot(dataFitFourFoldsNTomos,phi,fourFoldsNTomos)
%plot(phi,predictFourFoldsTomos,'m--')
annotation('textbox',dim,'String',strNTomos,'FitBoxToText','on');
xlabel('\phi_{coll} (rad)')
ylabel(['Four-fold coinc. Tomos Negative Mask/ ', num2str(meas_time), 's'])
legend({'Data simulated', '','Fit'},...
       'FontSize',8,'Location','northwest')
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})
grid on

%%
%%% TWO PHOTON-SOURCE: MULTI-EMISSION CORRECTION

% Correction of the coincidences by blocking two of the input modes corresponding to one source:

% When blocking the external modes (unentangled source), the occupation lists giving 4-fold contributions are R = (0,2,2,0), R = (0,3,3,0), and R = (0,4,4,0):

fourFolds_back_ext = fourFolds_02 + fourFolds_03;
fourFolds_back_extTomos = fourFoldsTomos02 + fourFoldsTomos03;
fourFolds_back_extNTomos = fourFoldsNTomos02 + fourFoldsNTomos03;
%Nc_back_ext = Nc_02 + Nc_03 + Nc_04;

% When blocking the internal modes (entangled source), the occupation lists giving 4-fold contributions are R = (2,0,0,2), R = (3,0,0,3), and R = (4,0,0,4):

fourFolds_back_int = fourFolds_20 + fourFolds_30;
fourFolds_back_intTomos = fourFoldsTomos20 + fourFoldsTomos30;
fourFolds_back_intNTomos = fourFoldsNTomos20 + fourFoldsNTomos30;
%Nc_back_int = Nc_20 + Nc_30 + Nc_40;

%%% background-subtracted coincidences

fourFolds_backsub = fourFolds - fourFolds_back_ext - fourFolds_back_int;
fourFolds_backsubTomos = fourFoldsTomos - fourFolds_back_extTomos - fourFolds_back_intTomos;
fourFolds_backsubNTomos = fourFoldsNTomos - fourFolds_back_extNTomos - fourFolds_back_intNTomos;

err_vec_backsub = sqrt(fourFolds/scans^2 + fourFolds_back_ext/scans_backround^2 + fourFolds_back_int/scans_backround^2);
err_vec_backsubTomos = sqrt(fourFoldsTomos/scans^2 + fourFolds_back_extTomos/scans_backround^2 + fourFolds_back_intTomos/scans_backround^2);
err_vec_backsubNTomos = sqrt(fourFoldsNTomos/scans^2 + fourFolds_back_extNTomos/scans_backround^2 + fourFolds_back_intNTomos/scans_backround^2);

% fit without tomo-stages
[dataFitFourFolds_backsub, gofFitFourFolds_backsub, outputFitFourFolds_backsub] = fit(phi', fourFolds_backsub', ft, 'StartPoint', [mean(fourFolds_backsub),std(fourFolds_backsub),1,d]);
coeff_backsub = coeffvalues(dataFitFourFolds_backsub);
coeff_uncert_backsub = confint(dataFitFourFolds_backsub,0.67);
predict_backsub = predint(dataFitFourFolds_backsub,phi,0.67,'functional','off');

V_fourFolds_backsub = 100*coeff_backsub(2)/coeff_backsub(1);
V_uncert_fit_backsub = 100*sqrt(((coeff_backsub(2)-coeff_uncert_backsub(1,2))/coeff_backsub(1))^2 + (coeff_backsub(2)*(coeff_backsub(1)-coeff_uncert_backsub(1,1))/(coeff_backsub(1)^2))^2);

minFourFolds_backsub = coeff_backsub(1)+coeff_backsub(2)*cos(coeff_backsub(3)*pi+coeff_backsub(4));
maxFourFolds_backsub = coeff_backsub(1)+coeff_backsub(2)*cos(coeff_backsub(3)*0+coeff_backsub(4));

var_max = maxFourFolds/scans^2 + max(fourFolds_back_int)/scans_backround^2 + max(fourFolds_back_ext)/scans_backround^2;
var_min = minFourFolds/scans^2 + min(fourFolds_back_int)/scans_backround^2 + min(fourFolds_back_ext)/scans_backround^2;
var = (var_max*minFourFolds_backsub^2 + var_min*maxFourFolds_backsub^2)*4/(maxFourFolds_backsub + minFourFolds_backsub)^4;
err_V_fourFolds_backsub = 100*sqrt(var);

% fit with tomo-stages
[dataFitFourFolds_backsubTomos, gofFitFourFolds_backsubTomos, outputFitFourFolds_backsubTomos] = fit(phi', fourFolds_backsubTomos', ft, 'StartPoint', [mean(fourFolds_backsubTomos),std(fourFolds_backsubTomos),1,d]);
coeff_backsubTomos = coeffvalues(dataFitFourFolds_backsubTomos);
coeff_uncert_backsubTomos = confint(dataFitFourFolds_backsubTomos,0.67);
predict_backsubTomos = predint(dataFitFourFolds_backsubTomos,phi,0.67,'functional','off');

[dataFitFourFolds_backsubNTomos, gofFitFourFolds_backsubNTomos, outputFitFourFolds_backsubNTomos] = fit(phi', fourFolds_backsubNTomos', ft, 'StartPoint', [mean(fourFolds_backsubNTomos),std(fourFolds_backsubNTomos),1,d]);
coeff_backsubNTomos = coeffvalues(dataFitFourFolds_backsubNTomos);
coeff_uncert_backsubNTomos = confint(dataFitFourFolds_backsubNTomos,0.67);
predict_backsubNTomos = predint(dataFitFourFolds_backsubNTomos,phi,0.67,'functional','off');

V_fourFolds_backsubTomos = 100*coeff_backsubTomos(2)/coeff_backsubTomos(1);
V_uncert_fit_backsubTomos = 100*sqrt(((coeff_backsubTomos(2)-coeff_uncert_backsubTomos(1,2))/coeff_backsubTomos(1))^2 + (coeff_backsubTomos(2)*(coeff_backsubTomos(1)-coeff_uncert_backsubTomos(1,1))/(coeff_backsubTomos(1)^2))^2);
V_fourFolds_backsubNTomos = 100*coeff_backsubNTomos(2)/coeff_backsubNTomos(1);
V_uncert_fit_backsubNTomos = 100*sqrt(((coeff_backsubNTomos(2)-coeff_uncert_backsubNTomos(1,2))/coeff_backsubNTomos(1))^2 + (coeff_backsubNTomos(2)*(coeff_backsubNTomos(1)-coeff_uncert_backsubNTomos(1,1))/(coeff_backsubNTomos(1)^2))^2);

minFourFolds_backsubTomos = coeff_backsubTomos(1)+coeff_backsubTomos(2)*cos(coeff_backsubTomos(3)*pi+coeff_backsubTomos(4));
maxFourFolds_backsubTomos = coeff_backsubTomos(1)+coeff_backsubTomos(2)*cos(coeff_backsubTomos(3)*0+coeff_backsubTomos(4));
minFourFolds_backsubNTomos = coeff_backsubNTomos(1)+coeff_backsubNTomos(2)*cos(coeff_backsubNTomos(3)*pi+coeff_backsubNTomos(4));
maxFourFolds_backsubNTomos = coeff_backsubNTomos(1)+coeff_backsubNTomos(2)*cos(coeff_backsubNTomos(3)*0+coeff_backsubNTomos(4));

var_maxTomos = maxFourFoldsTomos/scans^2 + max(fourFolds_back_intTomos)/scans_backround^2 + max(fourFolds_back_extTomos)/scans_backround^2;
var_minTomos = minFourFoldsTomos/scans^2 + min(fourFolds_back_intTomos)/scans_backround^2 + min(fourFolds_back_extTomos)/scans_backround^2;
varTomos = (var_maxTomos*minFourFolds_backsubTomos^2 + var_minTomos*maxFourFolds_backsubTomos^2)*4/(maxFourFolds_backsubTomos + minFourFolds_backsubTomos)^4;
err_V_fourFolds_backsubTomos = 100*sqrt(varTomos);
var_maxNTomos = maxFourFoldsNTomos/scans^2 + max(fourFolds_back_intNTomos)/scans_backround^2 + max(fourFolds_back_extNTomos)/scans_backround^2;
var_minNTomos = minFourFoldsNTomos/scans^2 + min(fourFolds_back_intNTomos)/scans_backround^2 + min(fourFolds_back_extNTomos)/scans_backround^2;
varNTomos = (var_maxNTomos*minFourFolds_backsubNTomos^2 + var_minNTomos*maxFourFolds_backsubNTomos^2)*4/(maxFourFolds_backsubNTomos + minFourFolds_backsubNTomos)^4;
err_V_fourFolds_backsubNTomos = 100*sqrt(varNTomos);

str_backsub = {['C=a+b*cos(c\phi+d), V=', num2str(round(V_fourFolds_backsub,2)), '\pm', num2str(round(err_V_fourFolds_backsub,3)), ', a=', num2str(round(coeff_backsub(1),1)), ', b=', num2str(round(coeff_backsub(2),1)), ', c=', num2str(round(coeff_backsub(3),2)), ', d=', num2str(round(coeff_backsub(4),2))]};
str_backsubTomos = {['C=a+b*cos(c\phi+d), V=', num2str(round(V_fourFolds_backsubTomos,2)), '\pm', num2str(round(err_V_fourFolds_backsubTomos,3)), ', a=', num2str(round(coeff_backsubTomos(1),1)), ', b=', num2str(round(coeff_backsubTomos(2),1)), ', c=', num2str(round(coeff_backsubTomos(3),2)), ', d=', num2str(round(coeff_backsubTomos(4),2))]};
str_backsubNTomos = {['C=a+b*cos(c\phi+d), V=', num2str(round(V_fourFolds_backsubNTomos,2)), '\pm', num2str(round(err_V_fourFolds_backsubNTomos,3)), ', a=', num2str(round(coeff_backsubNTomos(1),1)), ', b=', num2str(round(coeff_backsubNTomos(2),1)), ', c=', num2str(round(coeff_backsubNTomos(3),2)), ', d=', num2str(round(coeff_backsubNTomos(4),2))]};


figure()
errorbar(phi,fourFolds_backsubTomos,err_vec_backsubTomos,'.')
hold on
plot(dataFitFourFolds_backsubTomos,phi,fourFolds_backsubTomos)
%plot(phi,predict_backsubTomos,'m--')
annotation('textbox',dim,'String',str_backsubTomos,'FitBoxToText','on');
xlabel('\phi_{coll} (rad)')
ylabel(['Four-fold coinc. Tomos/ ', num2str(meas_time), 's'])
legend({'Data simulated', '','Fit'},...
       'FontSize',8,'Location','northwest')
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})
grid on

figure()
errorbar(phi,fourFolds_backsubNTomos,err_vec_backsubNTomos,'.')
hold on
plot(dataFitFourFolds_backsubNTomos,phi,fourFolds_backsubNTomos)
%plot(phi,predict_backsubNTomos,'m--')
annotation('textbox',dim,'String',str_backsubNTomos,'FitBoxToText','on');
xlabel('\phi_{coll} (rad)')
ylabel(['Four-fold coinc. Tomos Negative Mask/ ', num2str(meas_time), 's'])
legend({'Data simulated', '','Fit'},...
       'FontSize',8,'Location','northwest')
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})
grid on
%% Three-folds coincidences
comb_threeFolds = nchoosek((1:length(R_11)),3);
    
threeFolds = threeFolds11 + threeFolds02 + threeFolds20 + threeFolds12 + threeFolds21 + threeFolds03 + threeFolds30;
threeFoldsN = threeFoldsN11 + threeFoldsN02 + threeFoldsN20 + threeFoldsN12 + threeFoldsN21 + threeFoldsN03 + threeFoldsN30;

err_vecThreeFolds = sqrt(threeFolds)/scans;
err_vecThreeFoldsN = sqrt(threeFoldsN)/scans;

figure()
hold on
for k=1:size(threeFolds,1)
    errorbar(phi,threeFolds(k,:),err_vecThreeFolds(k,:),'.')
end
xlabel('\phi_{coll} (rad)')
ylabel(['Three-folds coincidences/',num2str(meas_time),'s'])
legend(['ch. ',num2str(comb_threeFolds(1,:))], ['ch. ',num2str(comb_threeFolds(2,:))], ['ch. ',num2str(comb_threeFolds(3,:))], ['ch. ',num2str(comb_threeFolds(4,:))])
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})

figure()
hold on
for k=1:size(threeFoldsN,1)
    errorbar(phi,threeFoldsN(k,:),err_vecThreeFoldsN(k,:),'.')
end
xlabel('\phi_{coll} (rad)')
ylabel(['Three-folds coincidences Negative Mask/',num2str(meas_time),'s'])
legend(['ch. ',num2str(comb_threeFolds(1,:))], ['ch. ',num2str(comb_threeFolds(2,:))], ['ch. ',num2str(comb_threeFolds(3,:))], ['ch. ',num2str(comb_threeFolds(4,:))])
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})

% Visibility three-folds
fit_threeFolds = struct('FitData', [], 'Gof', [], 'Output', [], 'Coeff', [], 'Visibility', []);
for k = 1:size(comb_threeFolds,1)
    [FitData, Gof, Output] = fit(phi', threeFolds(k,:)', ft, 'StartPoint', [mean(threeFolds(k,:)),std(threeFolds(k,:)),1,pi/2]);
    fit_threeFolds(k).FitData = FitData;
    fit_threeFolds(k).Gof = Gof;
    fit_threeFolds(k).Output = Output;
    fit_threeFolds(k).Coeff = coeffvalues(FitData);
    fit_threeFolds(k).Visibility = 100*fit_threeFolds(k).Coeff(2)/fit_threeFolds(k).Coeff(1);
end
fit_threeFoldsN = struct('FitData', [], 'Gof', [], 'Output', [], 'Coeff', [], 'Visibility', []);
for k = 1:size(comb_threeFolds,1)
    [FitData, Gof, Output] = fit(phi', threeFoldsN(k,:)', ft, 'StartPoint', [mean(threeFoldsN(k,:)),std(threeFoldsN(k,:)),1,pi/2]);
    fit_threeFoldsN(k).FitData = FitData;
    fit_threeFoldsN(k).Gof = Gof;
    fit_threeFoldsN(k).Output = Output;
    fit_threeFoldsN(k).Coeff = coeffvalues(FitData);
    fit_threeFoldsN(k).Visibility = 100*fit_threeFoldsN(k).Coeff(2)/fit_threeFoldsN(k).Coeff(1);
end

%% Three-folds coincidences TOMOS
comb_threeFolds = nchoosek((1:length(R_11)),3);
    
threeFoldsTomos = threeFoldsTomos11 + threeFoldsTomos02 + threeFoldsTomos20 + threeFoldsTomos12 + threeFoldsTomos21 + threeFoldsTomos03 + threeFoldsTomos30;
threeFoldsNTomos = threeFoldsNTomos11 + threeFoldsNTomos02 + threeFoldsNTomos20 + threeFoldsNTomos12 + threeFoldsNTomos21 + threeFoldsNTomos03 + threeFoldsNTomos30;

err_vecThreeFoldsTomos = sqrt(threeFoldsTomos)/scans;
err_vecThreeFoldsNTomos = sqrt(threeFoldsNTomos)/scans;

figure()
hold on
for k=1:size(threeFoldsTomos,1)
    errorbar(phi,threeFoldsTomos(k,:),err_vecThreeFoldsTomos(k,:),'.')
end
xlabel('\phi_{coll} (rad)')
ylabel(['Three-folds coincidences Tomos/',num2str(meas_time),'s'])
legend(['ch. ',num2str(comb_threeFolds(1,:))], ['ch. ',num2str(comb_threeFolds(2,:))], ['ch. ',num2str(comb_threeFolds(3,:))], ['ch. ',num2str(comb_threeFolds(4,:))])
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})

figure()
hold on
for k=1:size(threeFoldsNTomos,1)
    errorbar(phi,threeFoldsNTomos(k,:),err_vecThreeFoldsNTomos(k,:),'.')
end
xlabel('\phi_{coll} (rad)')
ylabel(['Three-folds coincidences Tomos Negative Mask/',num2str(meas_time),'s'])
legend(['ch. ',num2str(comb_threeFolds(1,:))], ['ch. ',num2str(comb_threeFolds(2,:))], ['ch. ',num2str(comb_threeFolds(3,:))], ['ch. ',num2str(comb_threeFolds(4,:))])
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})

% Visibility three-folds
fit_threeFoldsTomos = struct('FitData', [], 'Gof', [], 'Output', [], 'Coeff', [], 'Visibility', []);
for k = 1:size(comb_threeFolds,1)
    [FitData, Gof, Output] = fit(phi', threeFoldsTomos(k,:)', ft, 'StartPoint', [mean(threeFoldsTomos(k,:)),std(threeFoldsTomos(k,:)),1,pi/2]);
    fit_threeFoldsTomos(k).FitData = FitData;
    fit_threeFoldsTomos(k).Gof = Gof;
    fit_threeFoldsTomos(k).Output = Output;
    fit_threeFoldsTomos(k).Coeff = coeffvalues(FitData);
    fit_threeFoldsTomos(k).Visibility = 100*fit_threeFoldsTomos(k).Coeff(2)/fit_threeFoldsTomos(k).Coeff(1);
end
fit_threeFoldsNTomos = struct('FitData', [], 'Gof', [], 'Output', [], 'Coeff', [], 'Visibility', []);
for k = 1:size(comb_threeFolds,1)
    [FitData, Gof, Output] = fit(phi', threeFoldsNTomos(k,:)', ft, 'StartPoint', [mean(threeFoldsNTomos(k,:)),std(threeFoldsNTomos(k,:)),1,pi/2]);
    fit_threeFoldsNTomos(k).FitData = FitData;
    fit_threeFoldsNTomos(k).Gof = Gof;
    fit_threeFoldsNTomos(k).Output = Output;
    fit_threeFoldsNTomos(k).Coeff = coeffvalues(FitData);
    fit_threeFoldsNTomos(k).Visibility = 100*fit_threeFoldsNTomos(k).Coeff(2)/fit_threeFoldsNTomos(k).Coeff(1);
end

%% Two-folds coincidences
comb_twoFolds = nchoosek((1:length(R_11)),2);

twoFolds = twoFolds10 + twoFolds01 + twoFolds11 + twoFolds02 + twoFolds20 + twoFolds12 + twoFolds21 + twoFolds03 + twoFolds30;
twoFoldsN = twoFoldsN10 + twoFoldsN01 + twoFoldsN11 + twoFoldsN02 + twoFoldsN20 + twoFoldsN12 + twoFoldsN21 + twoFoldsN03 + twoFoldsN30;

twoFoldsS1 = twoFolds01 + twoFolds02 + twoFolds03;
twoFoldsS1N = twoFoldsN01 + twoFoldsN02 + twoFoldsN03;
twoFoldsS2 = twoFolds10 + twoFolds20 + twoFolds30;
twoFoldsS2N = twoFoldsN10 + twoFoldsN20 + twoFoldsN30;

err_vecTwoFolds = sqrt(twoFolds)/scans;
err_vecTwoFoldsN = sqrt(twoFoldsN)/scans;

figure()
hold on
for k=1:size(twoFolds,1)
    errorbar(phi,twoFolds(k,:),err_vecTwoFolds(k,:),'.')
end
xlabel('\phi_{coll} (rad)')
ylabel(['Two-folds coincidences/',num2str(meas_time),'s'])
legend(['ch. ',num2str(comb_twoFolds(1,:))] , ['ch. ',num2str(comb_twoFolds(2,:))], ['ch. ',num2str(comb_twoFolds(3,:))], ['ch. ',num2str(comb_twoFolds(4,:))], ['ch. ',num2str(comb_twoFolds(5,:))], ['ch. ',num2str(comb_twoFolds(6,:))])
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})

figure()
hold on
for k=1:size(twoFoldsN,1)
    errorbar(phi,twoFoldsN(k,:),err_vecTwoFoldsN(k,:),'.')
end
xlabel('\phi_{coll} (rad)')
ylabel(['Two-folds coincidences Negative Mask/',num2str(meas_time),'s'])
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})
legend(['ch. ',num2str(comb_twoFolds(1,:))] , ['ch. ',num2str(comb_twoFolds(2,:))], ['ch. ',num2str(comb_twoFolds(3,:))], ['ch. ',num2str(comb_twoFolds(4,:))], ['ch. ',num2str(comb_twoFolds(5,:))], ['ch. ',num2str(comb_twoFolds(6,:))])

%% Two-folds coincidences TOMOS
comb_twoFolds = nchoosek((1:length(R_11)),2);

twoFoldsTomos = twoFoldsTomos10 + twoFoldsTomos01 + twoFoldsTomos11 + twoFoldsTomos02 + twoFoldsTomos20 + twoFoldsTomos12 + twoFoldsTomos21 + twoFoldsTomos03 + twoFoldsTomos30;
twoFoldsNTomos = twoFoldsNTomos10 + twoFoldsNTomos01 + twoFoldsNTomos11 + twoFoldsNTomos02 + twoFoldsNTomos20 + twoFoldsNTomos12 + twoFoldsNTomos21 + twoFoldsNTomos03 + twoFoldsNTomos30;

twoFoldsS1Tomos = twoFoldsTomos01 + twoFoldsTomos02 + twoFoldsTomos03;
twoFoldsS1NTomos = twoFoldsNTomos01 + twoFoldsNTomos02 + twoFoldsNTomos03;
twoFoldsS2Tomos = twoFoldsTomos10 + twoFoldsTomos20 + twoFoldsTomos30;
twoFoldsS2NTomos = twoFoldsNTomos10 + twoFoldsNTomos20 + twoFoldsNTomos30;

err_vecTwoFoldsTomos = sqrt(twoFoldsTomos)/scans;
err_vecTwoFoldsNTomos = sqrt(twoFoldsNTomos)/scans;

figure()
hold on
for k=1:size(twoFoldsTomos,1)
    errorbar(phi,twoFoldsTomos(k,:),err_vecTwoFoldsTomos(k,:),'.')
end
xlabel('\phi_{coll} (rad)')
ylabel(['Two-folds coincidences Tomos/',num2str(meas_time),'s'])
legend(['ch. ',num2str(comb_twoFolds(1,:))] , ['ch. ',num2str(comb_twoFolds(2,:))], ['ch. ',num2str(comb_twoFolds(3,:))], ['ch. ',num2str(comb_twoFolds(4,:))], ['ch. ',num2str(comb_twoFolds(5,:))], ['ch. ',num2str(comb_twoFolds(6,:))])
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})

figure()
hold on
for k=1:size(twoFoldsNTomos,1)
    errorbar(phi,twoFoldsNTomos(k,:),err_vecTwoFoldsNTomos(k,:),'.')
end
xlabel('\phi_{coll} (rad)')
ylabel(['Two-folds coincidences Tomos Negative Mask/',num2str(meas_time),'s'])
set(gca,'XTick',[phi_min:pi/2:phi_max])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})
legend(['ch. ',num2str(comb_twoFolds(1,:))] , ['ch. ',num2str(comb_twoFolds(2,:))], ['ch. ',num2str(comb_twoFolds(3,:))], ['ch. ',num2str(comb_twoFolds(4,:))], ['ch. ',num2str(comb_twoFolds(5,:))], ['ch. ',num2str(comb_twoFolds(6,:))])
% PARAMETERSESTIMATION  Fit setup losses, BS reflectivities, and pump powers.
%   Solves a 12-parameter optimisation that minimises the relative error
%   between the simulated and measured singles, two-folds, three-folds, and
%   four-fold backgrounds. The measured values are hardcoded inside the local
%   parametersEvaluation function and correspond to the dataset used in the
%   Sci. Adv. 2024 paper — replace them with your own measurements before
%   re-fitting.
%
%   Three solvers are wired up: fmincon (SQP), ga + fmincon hybrid, and
%   MultiStart (commented out by default). Requires Optimization Toolbox and
%   Global Optimization Toolbox.
%
%   See also ExperimentSimulation_Tomos.

clearvars; close all; clc;
delete(gcp('nocreate'));
addpath(genpath(fileparts(mfilename('fullpath'))));

% --- Workers spawned by ga/fmincon (UseParallel=true) do NOT inherit the
%     client's path. Now that coincidenceProbability lives in Functions/ as
%     a separate file (rather than as a local function of this script),
%     it must be visible on every worker. Force-register the path on the
%     current pool here, before any optimiser is invoked. Idempotent.
repoRoot = fileparts(mfilename('fullpath'));
if isempty(gcp('nocreate'))
    parpool;
end
pctRunOnAll(['addpath(genpath(''' strrep(repoRoot, '''', '''''') '''));']);

%% Optimization Algorithm
rng default % For reproducibility

% Fitness function
fun = @parametersEvaluation;
nVar = 12;

% Bounds
% input losses
lb_eta_in = [0.4 0.4 0.35 0.4];
ub_eta_in = [0.8 0.8 0.8 0.85];
% output losses
lb_eta_out = [0.4 0.4 0.4 0.4];
ub_eta_out = [0.8 0.8 0.8 0.8];
% beam splitters splitting ratio
lb_nu_bs = [0.425 0.425];
ub_nu_bs = [0.55 0.55];
% input power
lb_power = [0.170 0.164];
ub_power = [0.178 0.174];

lb = horzcat(lb_eta_in, lb_eta_out, lb_nu_bs, lb_power);
ub = horzcat(ub_eta_in, ub_eta_out, ub_nu_bs, ub_power);

% Starting point
% input losses
x0_eta_in = [0.410975	0.639389	0.4	0.8];
% output losses
x0_eta_out = [0.633553	0.638745	0.497303	0.631929];
% beam splitters splitting ratio
x0_nu_bs = [0.51018	0.45];
% input power
x0_power = [0.175786 0.172];

x0 = horzcat(x0_eta_in, x0_eta_out, x0_nu_bs, x0_power);

% Options
optionsGA = optimoptions('ga','PlotFcn', {@gaplotbestf, @gaplotbestindiv}, ...
    'Display','iter', ...
    'PopulationSize',200, ...
    'UseParallel', true, ...
    'UseVectorized', false, ...
    'Generations',50);

fminconOptions = optimoptions(@fmincon,'PlotFcn',{'optimplotfval','optimplotx'},'MaxIterations',200,'MaxFunctionEvaluations',5000,'UseParallel',true,'Algorithm','sqp');

pattSearchOptions = optimoptions('patternsearch','PlotFcn',{@psplotbestf, @psplotbestx},'MaxIterations',200,'UseCompletePoll',true,'UseParallel',true);

%% fmincon
[x_fmin,fval_fmin,exitflag_fmin,output_fmin] = fmincon(fun,x0,[],[],[],[],lb,ub,[],fminconOptions)

%% Genetic algorithm
[x,Fval,exitFlag,output] = gamultiobj(fun,8,[],[],[],[],lb,ub,[],options)
[x_ga,fval_ga,exitFlag_ga,output_ga] = ga(fun,nVar,[],[],[],[],lb,ub,[],optionsGA)

%% Hybrid scheme
optionsGA = optimoptions(optionsGA,'HybridFcn',{@fmincon, fminconOptions});
[x_hybrid,fval_hybrid,exitflag_hybrid,output_hybrid] = ga(fun,nVar,[],[],[],[],lb,ub,[],optionsGA)

%% pattern search
[x_pattSearch,fval_pattSearch,exitflag_pattSearch,output_pattSearch] = patternsearch(fun,x0,[],[],[],[],lb,ub,[],pattSearchOptions)

%% Multistart
opts_ms = optimoptions(@fmincon,'Algorithm','sqp');

problem = createOptimProblem('fmincon','objective',...
    fun,'x0',x0,'lb',lb,'ub',ub,'options',opts_ms);

ms = MultiStart('UseParallel',true, ...
    'Display','iter', ...
    'FunctionTolerance',1e-3, ...
    'XTolerance',1e-4, ...
    'StartPointsToRun','bounds');

[x_ms, fval_ms, exitflag_ms, output_ms, solutions_ms] = run(ms,problem,50)

%% TEST 

% Inputs
meas_time = 60;
entangledState = 'psi_plus';
phi_min = pi/2;
phi_max = pi/2;
n_point = 1;

% Repetition rate
f = 80.9*10^6;

% Tau from DetectorModel
tau1 = 0.0594425;
tau2 = 0.052992;

% Occupation lists
R_10 = [1 0 0 1];
R_01 = [0 1 1 0];
R_11 = [1 1 1 1];
R_20 = [2 0 0 2];
R_02 = [0 2 2 0];
R_21 = [2 1 1 2];
R_12 = [1 2 2 1];
R_30 = [3 0 0 3];
R_03 = [0 3 3 0];

%%% Input parameters
%%% Losses and BS
eta_in = [0.410975	0.639389	0.4	0.8];
eta_out = [0.633553	0.638745	0.497303	0.631929];
nu_bs = [0.51018	0.45];

nu_tomos = [0.5 0.5 0.5 0.5];

% Power used
p1 = 0.175786; % mean value 0.174
p2 = 0.172; % mean value 0.168    

%%% Photon rates
syms squeezing n
pSagnac2 = (1-squeezing^2)*squeezing^(2*n);
pSagnac1 = ((1-0.5*squeezing^2)^2)*squeezing^(2*n);

% Squeezing parameters
gamma1 = sqrt(p1*tau1);
gamma2 = sqrt(p2*tau2);

%%% TRANSITION PROBABILITIES

    %%%% TWO-PHOTON EMISSION FROM ONE SOURCE
    
        %%%%% One emission from one source             
        pc_10 = coincidenceProbability(R_10,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);

        pc_01 = coincidenceProbability(R_01,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);

    %%%% FOUR-PHOTON EMISSION FROM BOTH SOURCES
    
        %%%%% One emission from each source             
        pc_11 = coincidenceProbability(R_11,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
    
        %%%%% Two emissions from one source        
        pc_20 = coincidenceProbability(R_20,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
    
        pc_02 = coincidenceProbability(R_02,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
    
    %%%% SIX-PHOTON EMISSION FROM BOTH SOURCES
    
        %%%%% One emission + two emissions        
        pc_21 = coincidenceProbability(R_21,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
    
        pc_12 = coincidenceProbability(R_12,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
    
        %%%%% Three emissions from one source
        pc_30 = coincidenceProbability(R_30,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);

        pc_03 = coincidenceProbability(R_03,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);

%%%    PHOTON RATES FOR TWO SOURCES

    %%%% TWO-PHOTON EMISSION FROM ONE SOURCE
    
        %%%%% One emission from one source 
        p_10_sym = subs(pSagnac1,[squeezing n],[gamma1 0])*subs(pSagnac2,[squeezing n],[gamma2 1]);
        r_10 = f*double(p_10_sym);
        p_01_sym = subs(pSagnac1,[squeezing n],[gamma1 1])*subs(pSagnac2,[squeezing n],[gamma2 0]);
        r_01 = f*double(p_01_sym);

        singles10 = meas_time*r_10*pc_10(1).SinglesTot;
        singles01 = meas_time*r_01*pc_01(1).SinglesTot;
        twoFoldsTomos10 = meas_time*r_10*pc_10(1).TwoFoldsTot;
        twoFoldsTomos01 = meas_time*r_01*pc_01(1).TwoFoldsTot;

    %%%% FOUR-PHOTON EMISSION FROM BOTH SOURCES
    
        %%%%% One emission from each source 
        p_11_sym = subs(pSagnac1,[squeezing n],[gamma1 1])*subs(pSagnac2,[squeezing n],[gamma2 1]);
        r_11 = f*double(p_11_sym);        

        threeFoldsTomos11 = meas_time*r_11*pc_11(1).ThreeFoldsTot;
        twoFoldsTomos11 = meas_time*r_11*pc_11(1).TwoFoldsTot;
        singles11 = meas_time*r_11*pc_11(1).SinglesTot;

        %%%%% Two emissions from one source
        r_20 = f*double(subs(pSagnac1,[squeezing n],[gamma1 0])*subs(pSagnac2,[squeezing n],[gamma2 2]));
        r_02 = f*double((3/4)*subs(pSagnac1,[squeezing n],[gamma1 2])*subs(pSagnac2,[squeezing n],[gamma2 0]));

        fourFoldsTomos20 = meas_time*r_20*pc_20(1).FourFoldsTot;
        fourFoldsTomos02 = meas_time*r_02*pc_02(1).FourFoldsTot;

        threeFoldsTomos20 = meas_time*r_20*pc_20(1).ThreeFoldsTot;
        twoFoldsTomos20 = meas_time*r_20*pc_20(1).TwoFoldsTot;
        singles20 = meas_time*r_20*pc_20(1).SinglesTot;

        threeFoldsTomos02 = meas_time*r_02*pc_02(1).ThreeFoldsTot;
        twoFoldsTomos02 = meas_time*r_02*pc_02(1).TwoFoldsTot;
        singles02 = meas_time*r_02*pc_02(1).SinglesTot;
    
    %%%% SIX-PHOTON EMISSION FROM BOTH SOURCES

        %%%%% One emission + two emissions
        %r_21 = 5.49;
        p_21_sym = subs(pSagnac1,[squeezing n],[gamma1 1])*subs(pSagnac2,[squeezing n],[gamma2 2]);
        r_21 = f*double(p_21_sym);

        p_12_sym = (3/4)*subs(pSagnac1,[squeezing n],[gamma1 2])*subs(pSagnac2,[squeezing n],[gamma2 1]);
        r_12 = f*double(p_12_sym);

        threeFoldsTomos21 = meas_time*r_21*pc_21(1).ThreeFoldsTot;
        twoFoldsTomos21 = meas_time*r_21*pc_21(1).TwoFoldsTot;
        singles21 = meas_time*r_21*pc_21(1).SinglesTot;

        threeFoldsTomos12 = meas_time*r_12*pc_12(1).ThreeFoldsTot;
        twoFoldsTomos12 = meas_time*r_12*pc_12(1).TwoFoldsTot;
        singles12 = meas_time*r_12*pc_12(1).SinglesTot;
    
        %%%%% Three emissions from one source
        r_30 = f*double(subs(pSagnac2,[squeezing n],[gamma2 3])*subs(pSagnac1,[squeezing n],[gamma1 0]));
        r_03 = f*double(subs(pSagnac2,[squeezing n],[gamma2 0])*(1/2)*subs(pSagnac1,[squeezing n],[gamma1 3]));

        fourFoldsTomos30 = meas_time*r_30*pc_30(1).FourFoldsTot;
        fourFoldsTomos03 = meas_time*r_03*pc_03(1).FourFoldsTot;

        threeFoldsTomos30 = meas_time*r_30*pc_30(1).ThreeFoldsTot;
        twoFoldsTomos30 = meas_time*r_30*pc_30(1).TwoFoldsTot;
        singles30 = meas_time*r_30*pc_30(1).SinglesTot;

        threeFoldsTomos03 = meas_time*r_03*pc_03(1).ThreeFoldsTot;
        twoFoldsTomos03 = meas_time*r_03*pc_03(1).TwoFoldsTot;
        singles03 = meas_time*r_03*pc_03(1).SinglesTot;

%%% Four-folds background coincidences

fourFolds_S2 = mean(fourFoldsTomos20 + fourFoldsTomos30);
fourFolds_S1 = mean(fourFoldsTomos02 + fourFoldsTomos03);

%%% Three-folds coincidences TOMOS
    
threeFoldsTomos = threeFoldsTomos11 + threeFoldsTomos02 + threeFoldsTomos20 + threeFoldsTomos12 + threeFoldsTomos21 + threeFoldsTomos03 + threeFoldsTomos30;

threeFolds123 =  mean(threeFoldsTomos(1,:));
threeFolds124 =  mean(threeFoldsTomos(2,:));
threeFolds134 =  mean(threeFoldsTomos(3,:));
threeFolds234 =  mean(threeFoldsTomos(4,:));
   
%%% Two-folds coincidences TOMOS

twoFoldsTomos = twoFoldsTomos10 + twoFoldsTomos01 + twoFoldsTomos11 + twoFoldsTomos02 + twoFoldsTomos20 + twoFoldsTomos12 + twoFoldsTomos21 + twoFoldsTomos03 + twoFoldsTomos30;

twoFolds12 =  mean(twoFoldsTomos(1,:));
twoFolds13 =  mean(twoFoldsTomos(2,:));
twoFolds14 =  mean(twoFoldsTomos(3,:));
twoFolds23 =  mean(twoFoldsTomos(4,:));
twoFolds24 =  mean(twoFoldsTomos(5,:));
twoFolds34 =  mean(twoFoldsTomos(6,:));

%%% Singles TOMOS
singles = singles10 + singles01 + singles11 + singles02 + singles20 + singles12 + singles21 + singles03 + singles30;

singles1 = mean(singles(1,:));
singles2 = mean(singles(2,:));
singles3 = mean(singles(3,:));
singles4 = mean(singles(4,:));

%% Function to minimize
function err = parametersEvaluation(parameters)

    % Inputs
    meas_time = 60;
    entangledState = 'psi_plus';
    phi_min = pi/2;
    phi_max = pi/2;
    n_point = 1;
    
    % Repetition rate
    f = 80.9*10^6;
    
    % Tau -> constant quantifying the nonlinear interaction of the medium
    % (see details in Optics Express, Vol. 29, Issue 5, pp. 6991-7002)
    tau1 = 0.0594425;
    tau2 = 0.052992;
    
    % Measured two-fold and three-fold + four-fold background
    avg12 = 72540;
    avg34 = 69855;
    avg13 = 2.2042e6;
    avg14 = 2.8174e6;
    avg23 = 2.1789e6;
    avg24 = 2.8455e6;
    
    avg124 = 19825;
    avg134 = 18246;
    avg234 = 18167;
    avg123 = 15450;
    
    avgS1 = 844.7;
    avgS2 = 1436.4;
    
    % Measured single detection events
    avgSingles1 = 1.5970976e7;
    avgSingles2 = 1.6037591e7;
    avgSingles3 = 1.7106402e7;
    avgSingles4 = 1.6718237e7;
    
    % Occupation lists
    R_10 = [1 0 0 1];
    R_01 = [0 1 1 0];
    R_11 = [1 1 1 1];
    R_20 = [2 0 0 2];
    R_02 = [0 2 2 0];
    R_21 = [2 1 1 2];
    R_12 = [1 2 2 1];
    R_30 = [3 0 0 3];
    R_03 = [0 3 3 0];
    
    %%% Input parameters
    %%% Losses
    eta_in = [parameters(1), parameters(2), parameters(3), parameters(4)];    
    eta_out = [parameters(5), parameters(6), parameters(7), parameters(8)];
    
    nu_bs = [parameters(9) parameters(10)];
    nu_tomos = [0.5 0.5 0.5 0.5];
    
    % Power used
    p1 = parameters(11); % mean value 0.174
    p2 = parameters(12); % mean value 0.168    
    
    %%% Photon rates
    syms squeezing n
    pSagnac2 = (1-squeezing^2)*squeezing^(2*n);
    pSagnac1 = ((1-0.5*squeezing^2)^2)*squeezing^(2*n);
    
    % Squeezing parameters
    gamma1 = sqrt(p1*tau1);
    gamma2 = sqrt(p2*tau2);
    
    %%% TRANSITION PROBABILITIES
    
        %%%% TWO-PHOTON EMISSION FROM ONE SOURCE
        
            %%%%% One emission from one source             
            pc_10 = coincidenceProbability(R_10,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);

            pc_01 = coincidenceProbability(R_01,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
    
        %%%% FOUR-PHOTON EMISSION FROM BOTH SOURCES
        
            %%%%% One emission from each source             
            pc_11 = coincidenceProbability(R_11,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        
            %%%%% Two emissions from one source        
            pc_20 = coincidenceProbability(R_20,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        
            pc_02 = coincidenceProbability(R_02,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        
        %%%% SIX-PHOTON EMISSION FROM BOTH SOURCES
        
            %%%%% One emission + two emissions        
            pc_21 = coincidenceProbability(R_21,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        
            pc_12 = coincidenceProbability(R_12,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
        
            %%%%% Three emissions from one source
            pc_30 = coincidenceProbability(R_30,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);

            pc_03 = coincidenceProbability(R_03,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState);
    
    %%%    PHOTON RATES FOR TWO SOURCES
    
        %%%% TWO-PHOTON EMISSION FROM ONE SOURCE
        
            %%%%% One emission from one source 
            p_10_sym = subs(pSagnac1,[squeezing n],[gamma1 0])*subs(pSagnac2,[squeezing n],[gamma2 1]);
            r_10 = f*double(p_10_sym);
            p_01_sym = subs(pSagnac1,[squeezing n],[gamma1 1])*subs(pSagnac2,[squeezing n],[gamma2 0]);
            r_01 = f*double(p_01_sym);
    
            singles10 = meas_time*r_10*pc_10(1).SinglesTot;
            singles01 = meas_time*r_01*pc_01(1).SinglesTot;
            twoFoldsTomos10 = meas_time*r_10*pc_10(1).TwoFoldsTot;
            twoFoldsTomos01 = meas_time*r_01*pc_01(1).TwoFoldsTot;

        %%%% FOUR-PHOTON EMISSION FROM BOTH SOURCES
        
            %%%%% One emission from each source 
            p_11_sym = subs(pSagnac1,[squeezing n],[gamma1 1])*subs(pSagnac2,[squeezing n],[gamma2 1]);
            r_11 = f*double(p_11_sym);        
    
            threeFoldsTomos11 = meas_time*r_11*pc_11(1).ThreeFoldsTot;
            twoFoldsTomos11 = meas_time*r_11*pc_11(1).TwoFoldsTot;
            singles11 = meas_time*r_11*pc_11(1).SinglesTot;
    
            %%%%% Two emissions from one source
            r_20 = f*double(subs(pSagnac1,[squeezing n],[gamma1 0])*subs(pSagnac2,[squeezing n],[gamma2 2]));
            r_02 = f*double((3/4)*subs(pSagnac1,[squeezing n],[gamma1 2])*subs(pSagnac2,[squeezing n],[gamma2 0]));
    
            fourFoldsTomos20 = meas_time*r_20*pc_20(1).FourFoldsTot;
            fourFoldsTomos02 = meas_time*r_02*pc_02(1).FourFoldsTot;
    
            threeFoldsTomos20 = meas_time*r_20*pc_20(1).ThreeFoldsTot;
            twoFoldsTomos20 = meas_time*r_20*pc_20(1).TwoFoldsTot;
            singles20 = meas_time*r_20*pc_20(1).SinglesTot;
    
            threeFoldsTomos02 = meas_time*r_02*pc_02(1).ThreeFoldsTot;
            twoFoldsTomos02 = meas_time*r_02*pc_02(1).TwoFoldsTot;
            singles02 = meas_time*r_02*pc_02(1).SinglesTot;
        
        %%%% SIX-PHOTON EMISSION FROM BOTH SOURCES
    
            %%%%% One emission + two emissions
            %r_21 = 5.49;
            p_21_sym = subs(pSagnac1,[squeezing n],[gamma1 1])*subs(pSagnac2,[squeezing n],[gamma2 2]);
            r_21 = f*double(p_21_sym);
    
            p_12_sym = (3/4)*subs(pSagnac1,[squeezing n],[gamma1 2])*subs(pSagnac2,[squeezing n],[gamma2 1]);
            r_12 = f*double(p_12_sym);
    
            threeFoldsTomos21 = meas_time*r_21*pc_21(1).ThreeFoldsTot;
            twoFoldsTomos21 = meas_time*r_21*pc_21(1).TwoFoldsTot;
            singles21 = meas_time*r_21*pc_21(1).SinglesTot;
    
            threeFoldsTomos12 = meas_time*r_12*pc_12(1).ThreeFoldsTot;
            twoFoldsTomos12 = meas_time*r_12*pc_12(1).TwoFoldsTot;
            singles12 = meas_time*r_12*pc_12(1).SinglesTot;
        
            %%%%% Three emissions from one source
            r_30 = f*double(subs(pSagnac2,[squeezing n],[gamma2 3])*subs(pSagnac1,[squeezing n],[gamma1 0]));
            r_03 = f*double(subs(pSagnac2,[squeezing n],[gamma2 0])*(1/2)*subs(pSagnac1,[squeezing n],[gamma1 3]));
    
            fourFoldsTomos30 = meas_time*r_30*pc_30(1).FourFoldsTot;
            fourFoldsTomos03 = meas_time*r_03*pc_03(1).FourFoldsTot;
    
            threeFoldsTomos30 = meas_time*r_30*pc_30(1).ThreeFoldsTot;
            twoFoldsTomos30 = meas_time*r_30*pc_30(1).TwoFoldsTot;
            singles30 = meas_time*r_30*pc_30(1).SinglesTot;
    
            threeFoldsTomos03 = meas_time*r_03*pc_03(1).ThreeFoldsTot;
            twoFoldsTomos03 = meas_time*r_03*pc_03(1).TwoFoldsTot;
            singles03 = meas_time*r_03*pc_03(1).SinglesTot;

    %%% Four-folds background coincidences
    
    fourFolds_S2 = mean(fourFoldsTomos20 + fourFoldsTomos30);
    fourFolds_S1 = mean(fourFoldsTomos02 + fourFoldsTomos03);
    
    %%% Three-folds coincidences TOMOS
        
    threeFoldsTomos = threeFoldsTomos11 + threeFoldsTomos02 + threeFoldsTomos20 + threeFoldsTomos12 + threeFoldsTomos21 + threeFoldsTomos03 + threeFoldsTomos30;
    
    threeFolds123 =  mean(threeFoldsTomos(1,:));
    threeFolds124 =  mean(threeFoldsTomos(2,:));
    threeFolds134 =  mean(threeFoldsTomos(3,:));
    threeFolds234 =  mean(threeFoldsTomos(4,:));
       
    %%% Two-folds coincidences TOMOS
    
    twoFoldsTomos = twoFoldsTomos10 + twoFoldsTomos01 + twoFoldsTomos11 + twoFoldsTomos02 + twoFoldsTomos20 + twoFoldsTomos12 + twoFoldsTomos21 + twoFoldsTomos03 + twoFoldsTomos30;
    
    twoFolds12 =  mean(twoFoldsTomos(1,:));
    twoFolds13 =  mean(twoFoldsTomos(2,:));
    twoFolds14 =  mean(twoFoldsTomos(3,:));
    twoFolds23 =  mean(twoFoldsTomos(4,:));
    twoFolds24 =  mean(twoFoldsTomos(5,:));
    twoFolds34 =  mean(twoFoldsTomos(6,:));

    %%% Singles TOMOS
    singles = singles10 + singles01 + singles11 + singles02 + singles20 + singles12 + singles21 + singles03 + singles30;

    singles1 = mean(singles(1,:));
    singles2 = mean(singles(2,:));
    singles3 = mean(singles(3,:));
    singles4 = mean(singles(4,:));

    %%% Evaluation of the error

%     err(1) = abs(threeFolds123-avg123)/avg123;
%     err(2) = abs(threeFolds124-avg124)/avg124;
%     err(3) = abs(threeFolds134-avg134)/avg134;
%     err(4) = abs(threeFolds234-avg234)/avg234;
%     err(5) = abs(twoFolds12-avg12)/avg12;
%     err(6) = abs(twoFolds13-avg13)/avg13;
%     err(7) = abs(twoFolds14-avg14)/avg14;
%     err(8) = abs(twoFolds23-avg23)/avg23;
%     err(9) = abs(twoFolds24-avg24)/avg24;
%     err(10) = abs(twoFolds34-avg34)/avg34;
    
    err = abs(fourFolds_S1-avgS1)/avgS1 + abs(fourFolds_S2-avgS2)/avgS2 +...
        abs(threeFolds123-avg123)/avg123 + abs(threeFolds124-avg124)/avg124 + abs(threeFolds134-avg134)/avg134 + abs(threeFolds234-avg234)/avg234 +...
        abs(twoFolds12-avg12)/avg12 + abs(twoFolds13-avg13)/avg13 + abs(twoFolds14-avg14)/avg14 + abs(twoFolds23-avg23)/avg23 + abs(twoFolds24-avg24)/avg24 + abs(twoFolds34-avg34)/avg34 +...
        abs(singles1-avgSingles1)/avgSingles1 + abs(singles2-avgSingles2)/avgSingles2 + abs(singles3-avgSingles3)/avgSingles3 + abs(singles4-avgSingles4)/avgSingles4;
    
end

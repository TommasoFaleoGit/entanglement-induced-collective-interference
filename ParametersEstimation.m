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
addpath(genpath(fileparts(mfilename('fullpath'))));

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
%[x,Fval,exitFlag,output] = gamultiobj(fun,8,[],[],[],[],lb,ub,[],options)
%[x_ga,fval_ga,exitFlag_ga,output_ga] = ga(fun,nVar,[],[],[],[],lb,ub,[],optionsGA)

%% Hybrid scheme
optionsGA = optimoptions(optionsGA,'HybridFcn',{@fmincon, fminconOptions});
[x_hybrid,fval_hybrid,exitflag_hybrid,output_hybrid] = ga(fun,nVar,[],[],[],[],lb,ub,[],optionsGA)

%% pattern search
%[x_pattSearch,fval_pattSearch,exitflag_pattSearch,output_pattSearch] = patternsearch(fun,x0,[],[],[],[],lb,ub,[],pattSearchOptions)

%% Multistart
opts_ms = optimoptions(@fmincon,'Algorithm','sqp');

problem = createOptimProblem('fmincon','objective',...
    fun,'x0',x0,'lb',lb,'ub',ub,'options',opts_ms);

ms = MultiStart('UseParallel',true, ...
    'Display','iter', ...
    'FunctionTolerance',1e-6, ...
    'XTolerance',1e-4, ...
    'StartPointsToRun','bounds');

%[x_ms, fval_ms, exitflag_ms, output_ms, solutions_ms] = run(ms,problem,50)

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

%% Variation to coincCollectiveInt_Tomos
function p = coincidenceProbability(R,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState)
    
    %global entangledState phi_min phi_max n_point

    n = length(R);
    N = sum(R);

    % Basis vector states
    i1 = [1 0]';
    i2 = [0 1]';

    if n==2
        phase = 0;
    else
        if strcmp(entangledState,'psi_minus')
            phase = [0 pi*ones(1,(n-2)/2) 0];
        elseif strcmp(entangledState,'psi_plus')
            phase = [0 zeros(1,(n-2)/2) 0];
        else
            warning('The selected entangled state is not supported, choose between "psi_minus" or "psi_plus"')
        end
    end
    
    % Single-particle unitary matrix
    U = unitary_losses(n,eta_in,eta_out,nu_bs);
    
    % Input state: mode occupation and mode assignment lists
    R_ext = mode_occupation_losses(n,R);
    E = assignment_list(R_ext,N);
    
    % Normalization factor input state
    R_mod = multinomialcoeff(N,R_ext);
    
    % Permutations of the mode occupation list and transversal Σ(R)
    [SigmaR, indexR] = transversal(R_ext,N);
    
    % Output states in terms of the mode occupation and mode assignment lists
    S = occupation_list_out(R_ext,n);
    F = assignment_list(S,N);
    S_reduced = reduced_out_events(n,S);
    
    % Normalization factors output states
    S_mod = multinomialcoeff(N,S);

    % Internal states    
    % Internal assignment list and vector state
    [~,I_transv,raw_bar_cI,raw_cI] = int_state(R);
    
    % coincidences vs collective phase
    delta_phi = n_point^(-1);
    phi = linspace(phi_min,phi_max,1/delta_phi);
    
    p_matrix = zeros(size(F,1),1/delta_phi);
    %WaitMessage = parfor_wait(delta_phi^(-1), 'Waitbar', true);
    
    for k=1:delta_phi^(-1)
        phase_iter = [phi(k) phase(2:end)];
        c_I_iter = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase_iter);
        Omega_iter = superposition(R,SigmaR,indexR,I_transv,c_I_iter,i1,i2);
        rho_e_iter = rho_coeff(SigmaR,Omega_iter,R_mod);
        p_matrix(:,k) = prob_vec(indexR,S_mod,rho_e_iter,U,E,F);
        %WaitMessage.Send;
        %pause(0.00001);
    end
    %WaitMessage.Destroy
    
    
    % ADDITIONAL TOMO STAGES
    D = S_reduced;
    p_in = p_matrix;
    p_in(sum(D==0,2)==size(D,2),:) = [];
    D(sum(D==0,2)==size(D,2),:) = [];
    
    % Single-particle unitary matrix
    U_tomos = unitary_tomos(n,nu_tomos);
    
    % Input state: mode occupation and mode assignment lists
    D_ext = mode_occupation_tomos(D);
    J = assignment_list_tomos(D_ext);
    
    % Normalization factor input state
    D_mod = multinomialcoeff_tomos(D_ext);
    
    % Permutations of the mode occupation list and transversal Σ(R)
    SigmaD = transversal_tomos(D_ext);
    
    % Output states in terms of the mode occupation and mode assignment lists
    Q = occupation_list_out_tomos(D_ext,n);
    K = assignment_list_tomos(Q);
    %Q_reduced = reduced_out_events(n,S);
    
    % Normalization factors output states
    Q_mod = multinomialcoeff_tomos(Q);
    
    % Index coincidences
    [combdetectorsFourFolds, combdetectorsThreeFolds, combdetectorsTwoFolds] = channel_combination(D_ext,n);
    detectors = 1:size(D_ext,2);
    indexList = Indexing(Q,combdetectorsFourFolds,combdetectorsThreeFolds,combdetectorsTwoFolds,detectors);
    
    % Probabilities
    p = ProbEval(p_in,U_tomos,D_ext,n,D_mod,SigmaD,J,Q_mod,K,indexList);

end

%% Index coincidences
function indexList = Indexing(Q, combdetectorsFourFolds, combdetectorsThreeFolds, combdetectorsTwoFolds, detectors)
    
    indexList = struct('AllIndex',[],'indexFourFolds',{},'indexFourFoldsN',{},'indexFourFoldsCounter',[],'indexFourFoldsNCounter',[], ...
    'indexThreeFolds',{},'indexThreeFoldsN',{},'indexThreeFoldsCounter',[],'indexThreeFoldsNCounter',[], ...
    'indexTwoFolds',{},'indexTwoFoldsN',{},'indexTwoFoldsCounter',[],'indexTwoFoldsNCounter',[], ...
    'indexSingles',{},'indexSinglesCounter',[]);
    
    index = [];
    singles_ch = [1 2; 3 4; 5 6; 7 8];

    for j = 1:length(Q)
        % Singles
        for k = 1:size(singles_ch,1)
            n1 = Q(j).OccupationList(:,singles_ch(k,1));
            n2 = Q(j).OccupationList(:,singles_ch(k,2));
            
            if ~isempty([num2str(find(or(n1>=1,n2>=1))')])
                indexList(j).indexSingles(k,:) = {find(or(n1>=1,n2>=1))'};
                indexList(j).indexSinglesCounter = horzcat(indexList(j).indexSinglesCounter, k);
            else
                indexList(j).indexSingles(k,1) = {0};
            end
        end
        % Four-folds
        for k = 1:size(combdetectorsFourFolds,1)
            n1 = Q(j).OccupationList(:,combdetectorsFourFolds(k,1));
            n2 = Q(j).OccupationList(:,combdetectorsFourFolds(k,2));
            n3 = Q(j).OccupationList(:,combdetectorsFourFolds(k,3));
            n4 = Q(j).OccupationList(:,combdetectorsFourFolds(k,4));
            channels_supp = detectors(and(detectors~=combdetectorsFourFolds(k,1),and(detectors~=combdetectorsFourFolds(k,2),and(detectors~=combdetectorsFourFolds(k,3),detectors~=combdetectorsFourFolds(k,4)))));
            negativeMask = Q(j).OccupationList(:,channels_supp);

            if ~isempty([num2str(find(and(n1>=1,and(n2>=1,and(n3>=1,n4>=1))))')])
                indexList(j).indexFourFolds(k,:) = {find(and(n1>=1,and(n2>=1,and(n3>=1,n4>=1))))'};
                indexList(j).indexFourFoldsCounter = horzcat(indexList(j).indexFourFoldsCounter, k);
            else
                indexList(j).indexFourFolds(k,1) = {0};
            end
            if ~isempty([num2str(find(and(n1+n2+n3+n4>=4,and(n1>=1,and(n2>=1,and(n3>=1,and(n4>=1,sum(negativeMask,2)==0))))))')])
                indexList(j).indexFourFoldsN(k,:) = {find(and(n1+n2+n3+n4>=4,and(n1>=1,and(n2>=1,and(n3>=1,and(n4>=1,sum(negativeMask,2)==0))))))'};
                indexList(j).indexFourFoldsNCounter = horzcat(indexList(j).indexFourFoldsNCounter, k);
            else
                indexList(j).indexFourFoldsN(k,1) = {0};
            end
        end
        % Three-folds
        for k = 1:size(combdetectorsThreeFolds,1)
            n1 = Q(j).OccupationList(:,combdetectorsThreeFolds(k,1));
            n2 = Q(j).OccupationList(:,combdetectorsThreeFolds(k,2));
            n3 = Q(j).OccupationList(:,combdetectorsThreeFolds(k,3));
            channels_supp = detectors(and(detectors~=combdetectorsThreeFolds(k,1),and(detectors~=combdetectorsThreeFolds(k,2),detectors~=combdetectorsThreeFolds(k,3))));
            negativeMask = Q(j).OccupationList(:,channels_supp);

            if ~isempty([num2str(find(and(n1>=1,and(n2>=1,n3>=1)))')])
                indexList(j).indexThreeFolds(k,:) = {find(and(n1>=1,and(n2>=1,n3>=1)))'};
                indexList(j).indexThreeFoldsCounter = horzcat(indexList(j).indexThreeFoldsCounter, k);
            else
                indexList(j).indexThreeFolds(k,1) = {0};
            end
            if ~isempty([num2str(find(and(n1+n2+n3>=3,and(n1>=1,and(n2>=1,and(n3>=1,sum(negativeMask,2)==0)))))')])
                indexList(j).indexThreeFoldsN(k,:) = {find(and(n1+n2+n3>=3,and(n1>=1,and(n2>=1,and(n3>=1,sum(negativeMask,2)==0)))))'};
                indexList(j).indexThreeFoldsNCounter = horzcat(indexList(j).indexThreeFoldsNCounter, k);
            else
                indexList(j).indexThreeFoldsN(k,1) = {0};
            end
        end
        % Two-folds
        for k = 1:size(combdetectorsTwoFolds,1)
            n1 = Q(j).OccupationList(:,combdetectorsTwoFolds(k,1));
            n2 = Q(j).OccupationList(:,combdetectorsTwoFolds(k,2));
            channels_supp = detectors(and(detectors~=combdetectorsTwoFolds(k,1),detectors~=combdetectorsTwoFolds(k,2)));
            negativeMask = Q(j).OccupationList(:,channels_supp);

            if ~isempty([num2str(find(and(n1>=1,n2>=1))')])
                indexList(j).indexTwoFolds(k,:) = {find(and(n1>=1,n2>=1))'};
                indexList(j).indexTwoFoldsCounter = horzcat(indexList(j).indexTwoFoldsCounter, k);
            else
                indexList(j).indexTwoFolds(k,1) = {0};
            end
            if ~isempty([num2str(find(and(n1+n2>=2,and(n1>=1,and(n2>=1,sum(negativeMask,2)==0))))')])
                indexList(j).indexTwoFoldsN(k,:) = {find(and(n1+n2>=2,and(n1>=1,and(n2>=1,sum(negativeMask,2)==0))))'};
                indexList(j).indexTwoFoldsNCounter = horzcat(indexList(j).indexTwoFoldsNCounter, k);
            else
                indexList(j).indexTwoFoldsN(k,1) = {0};
            end
        end
    end
    
    for j = 1:length(indexList)
        for k = 1:length(indexList(j).indexSingles)
            index = vertcat(index, cell2mat(indexList(j).indexSingles(k))');
        end
        for k = 1:length(indexList(j).indexFourFolds)
            index = vertcat(index, cell2mat(indexList(j).indexFourFolds(k))');
        end
        for k = 1:length(indexList(j).indexThreeFolds)
            index = vertcat(index, cell2mat(indexList(j).indexThreeFolds(k))');
        end
        for k = 1:length(indexList(j).indexTwoFolds)
            index = vertcat(index, cell2mat(indexList(j).indexTwoFolds(k))');
        end
        
        index = unique(index);
        index(index==0) = [];
        indexList(j).AllIndex = index;
        index = [];
    end

end

%% Output probabilities
function p = ProbEval(p_matrix,U_tomos,D_ext,n,D_mod,SigmaD,J,Q_mod,K,indexList)

    p = struct('AllOutEvents',[],'ProbabilityIn',[],'ProbabilityOut',[], ...
        'FourFoldsEvents',[],'FourFoldsProbability',[],'FourFoldsNEvents',[],'FourFoldsNProbability',[],'FourFoldsTot',[], 'FourFoldsNTot',[], ...
        'ThreeFoldsEvents',[],'ThreeFoldsProbability',[],'ThreeFoldsNEvents',[],'ThreeFoldsNProbability',[],'ThreeFoldsTot',[], 'ThreeFoldsNTot',[], ...
        'TwoFoldsEvents',[],'TwoFoldsProbability',[],'TwoFoldsNEvents',[],'TwoFoldsNProbability',[],'TwoFoldsTot',[], 'TwoFoldsNTot',[], ...
        'SinglesEvents',[],'SinglesProbability',[],'SinglesTot',[]);

    combTomoThreeFolds = combinator(size(U_tomos,1)/2,3,'c');
    combTomoTwoFolds = combinator(size(U_tomos,1)/2,2,'c');
    [~, combdetectorsThreeFolds, combdetectorsTwoFolds] = channel_combination(D_ext,n);
    channels = 1:n;
    singles_ch = [1 2; 3 4; 5 6; 7 8];
    
    p(1).FourFoldsTot = 0;
    p(1).FourFoldsNTot = 0;

    index = 1;
    indexTomoDetectThreeFolds = [];
    for k = 1:size(combTomoThreeFolds,1)
        vec = [2*combTomoThreeFolds(k,1)-1 2*combTomoThreeFolds(k,1); 2*combTomoThreeFolds(k,2)-1 2*combTomoThreeFolds(k,2); 2*combTomoThreeFolds(k,3)-1 2*combTomoThreeFolds(k,3)];
        for j = vec(1,:)
            for l = vec(2,:)
                for m = vec(3,:)
                    combTomoDetectThreeFolds(index,:,k) = [j l m];
                    indexTomoDetectThreeFolds(k,index) = find(sum(combTomoDetectThreeFolds(index,:,k)==combdetectorsThreeFolds,2)==3);
                    index = index + 1;
                end
            end
        end
        index = 1;
    end

    index = 1;
    indexTomoDetectTwoFolds = [];
    for k = 1:size(combTomoTwoFolds,1)
        vec = [2*combTomoTwoFolds(k,1)-1 2*combTomoTwoFolds(k,1); 2*combTomoTwoFolds(k,2)-1 2*combTomoTwoFolds(k,2)];
        for j = vec(1,:)
            for l = vec(2,:)
                combTomoDetectTwoFolds(index,:,k) = [j l];
                indexTomoDetectTwoFolds(k,index) = find(sum(combTomoDetectTwoFolds(index,:,k)==combdetectorsTwoFolds,2)==2);
                index = index + 1;
            end
        end
        index = 1;
    end

    for j = 1:length(D_mod)
        p(j).AllOutEvents = indexList(j).AllIndex;
        p(j).ProbabilityIn = p_matrix(j,:);
        F = cell2mat(K(j).AssignmentList);
        N = size(F,2);
        r = size(F,1);
        sum_vec = 0;

        for k = 1:r
            prod = 1;
            for kk = 1:size(SigmaD(j).IndexTransversal,1)
                Emu = perm(SigmaD(j).IndexTransversal,cell2mat(J(j,:)),kk);
                for n = 1:N
                    prod = prod*U_tomos(F(k,n),Emu(n))*conj(U_tomos(F(k,n),Emu(n)));
                end
                sum_vec = sum_vec + prod;
                prod = 1;
            end
            p(j).ProbabilityOut(k,:) = (Q_mod(j).Cardinality(k)/D_mod(j))*p(j).ProbabilityIn*sum_vec;
            sum_vec = 0;
        end
    
        % FOUR-FOLDS
        p(j).FourFoldsEvents = indexList(j).indexFourFolds;
        p(j).FourFoldsNEvents = indexList(j).indexFourFoldsN;
        if sum(cell2mat(p(j).FourFoldsEvents)==zeros(size(p(j).FourFoldsEvents,1),1)) == size(p(j).FourFoldsEvents,1)
            p(j).FourFoldsProbability = 0;
        else
            for k = 1:size(p(j).FourFoldsEvents,1)
                index_vec = sum(cell2mat(p(j).FourFoldsEvents(k,:))==p(j).AllOutEvents,2);
                p(j).FourFoldsProbability(k,:) = sum(p(j).ProbabilityOut(logical(index_vec),:),1);
            end
            p(1).FourFoldsTot = p(1).FourFoldsTot + sum(p(j).FourFoldsProbability,1);
        end
        if sum(cell2mat(p(j).FourFoldsNEvents)==zeros(size(p(j).FourFoldsNEvents,1),1)) == size(p(j).FourFoldsNEvents,1)
            p(j).FourFoldsNProbability = 0;
        else
            for k = 1:size(p(j).FourFoldsNEvents,1)
                index_vec = sum(cell2mat(p(j).FourFoldsNEvents(k,:))==p(j).AllOutEvents,2);
                p(j).FourFoldsNProbability(k,:) = sum(p(j).ProbabilityOut(logical(index_vec),:),1);
            end
            p(1).FourFoldsNTot = p(1).FourFoldsNTot + sum(p(j).FourFoldsNProbability,1);
        end
    end

   % THREE FOLDS
    p(1).ThreeFoldsTot = zeros(size(combTomoThreeFolds,1),length(p(1).ProbabilityIn));
    p(1).ThreeFoldsNTot = zeros(size(combTomoThreeFolds,1),length(p(1).ProbabilityIn));
    for j = 1:length(D_mod)
        p(j).ThreeFoldsEvents = indexList(j).indexThreeFolds;
        p(j).ThreeFoldsNEvents = indexList(j).indexThreeFoldsN;
        for k = 1:size(indexTomoDetectThreeFolds,1)
            if sum(cell2mat(p(j).ThreeFoldsEvents(indexTomoDetectThreeFolds(k,:)))==zeros(size(p(j).ThreeFoldsEvents(indexTomoDetectThreeFolds(k,:)),1),1)) == size(p(j).ThreeFoldsEvents(indexTomoDetectThreeFolds(k,:)),1)
                p(j).ThreeFoldsProbability(k,:) = zeros(1,length(p(j).ProbabilityIn));
            else
                p(j).ThreeFoldsProbability(k,:) = zeros(1,length(p(j).ProbabilityIn));
                for kk = indexTomoDetectThreeFolds(k,:)
                    index_vec = sum(cell2mat(p(j).ThreeFoldsEvents(kk,:))==p(j).AllOutEvents,2);
                    p(j).ThreeFoldsProbability(kk,:) = sum(p(j).ProbabilityOut(logical(index_vec),:),1);
                end
                p(1).ThreeFoldsTot(k,:) = p(1).ThreeFoldsTot(k,:) + sum(p(j).ThreeFoldsProbability(indexTomoDetectThreeFolds(k,1):indexTomoDetectThreeFolds(k,end),:),1);
            end
            if sum(cell2mat(p(j).ThreeFoldsNEvents(indexTomoDetectThreeFolds(k,:)))==zeros(size(p(j).ThreeFoldsNEvents(indexTomoDetectThreeFolds(k,:)),1),1)) == size(p(j).ThreeFoldsNEvents(indexTomoDetectThreeFolds(k,:)),1)
                p(j).ThreeFoldsNProbability(k,:) = zeros(1,length(p(j).ProbabilityIn));
            else
                p(j).ThreeFoldsNProbability(k,:) = zeros(1,length(p(j).ProbabilityIn));
                for kk = indexTomoDetectThreeFolds(k,:)
                    index_vec = sum(cell2mat(p(j).ThreeFoldsNEvents(kk,:))==p(j).AllOutEvents,2);
                    p(j).ThreeFoldsNProbability(kk,:) = sum(p(j).ProbabilityOut(logical(index_vec),:),1);
                end
                p(1).ThreeFoldsNTot(k,:) = p(1).ThreeFoldsNTot(k,:) + sum(p(j).ThreeFoldsNProbability(indexTomoDetectThreeFolds(k,1):indexTomoDetectThreeFolds(k,end),:),1);
            end
        end
    end

    % TWO FOLDS
    p(1).TwoFoldsTot = zeros(size(combTomoTwoFolds,1),length(p(1).ProbabilityIn));
    p(1).TwoFoldsNTot = zeros(size(combTomoTwoFolds,1),length(p(1).ProbabilityIn));
    for j = 1:length(D_mod)
        p(j).TwoFoldsEvents = indexList(j).indexTwoFolds;
        p(j).TwoFoldsNEvents = indexList(j).indexTwoFoldsN;
        for k = 1:size(indexTomoDetectTwoFolds,1)
            if sum(cell2mat(p(j).TwoFoldsEvents(indexTomoDetectTwoFolds(k,:)))==zeros(size(p(j).TwoFoldsEvents(indexTomoDetectTwoFolds(k,:)),1),1)) == size(p(j).TwoFoldsEvents(indexTomoDetectTwoFolds(k,:)),1)
                p(j).TwoFoldsProbability(k,:) = zeros(1,length(p(j).ProbabilityIn));
            else
                p(j).TwoFoldsProbability(k,:) = zeros(1,length(p(j).ProbabilityIn));
                for kk = indexTomoDetectTwoFolds(k,:)
                    index_vec = sum(cell2mat(p(j).TwoFoldsEvents(kk,:))==p(j).AllOutEvents,2);
                    p(j).TwoFoldsProbability(kk,:) = sum(p(j).ProbabilityOut(logical(index_vec),:),1);
                end
                p(1).TwoFoldsTot(k,:) = p(1).TwoFoldsTot(k,:) + sum(p(j).TwoFoldsProbability(indexTomoDetectTwoFolds(k,1):indexTomoDetectTwoFolds(k,end),:),1);
            end
            if sum(cell2mat(p(j).TwoFoldsNEvents(indexTomoDetectTwoFolds(k,:)))==zeros(size(p(j).TwoFoldsNEvents(indexTomoDetectTwoFolds(k,:)),1),1)) == size(p(j).TwoFoldsNEvents(indexTomoDetectTwoFolds(k,:)),1)
                p(j).TwoFoldsNProbability(k,:) = zeros(1,length(p(j).ProbabilityIn));
            else
                p(j).TwoFoldsNProbability(k,:) = zeros(1,length(p(j).ProbabilityIn));
                for kk = indexTomoDetectTwoFolds(k,:)
                    index_vec = sum(cell2mat(p(j).TwoFoldsNEvents(kk,:))==p(j).AllOutEvents,2);
                    p(j).TwoFoldsNProbability(kk,:) = sum(p(j).ProbabilityOut(logical(index_vec),:),1);
                end
                p(1).TwoFoldsNTot(k,:) = p(1).TwoFoldsNTot(k,:) + sum(p(j).TwoFoldsNProbability(indexTomoDetectTwoFolds(k,1):indexTomoDetectTwoFolds(k,end),:),1);
            end
        end
    end

    % SINGLES
    p(1).SinglesTot = zeros(size(singles_ch,1),length(p(1).ProbabilityIn));
    for j = 1:length(D_mod)
        p(j).SinglesEvents = indexList(j).indexSingles;
        for k = 1:size(singles_ch,1)
            if isempty(cell2mat(p(j).SinglesEvents(channels(k))))
                p(j).SinglesProbability(k,:) = zeros(1,length(p(j).ProbabilityIn));
            else
                p(j).SinglesProbability(k,:) = zeros(1,length(p(j).ProbabilityIn));
                index_vec = sum(cell2mat(p(j).SinglesEvents(k,:))==p(j).AllOutEvents,2);
                p(j).SinglesProbability(k,:) = sum(p(j).ProbabilityOut(logical(index_vec),:),1);
                p(1).SinglesTot(k,:) = p(1).SinglesTot(k,:) + sum(p(j).ProbabilityOut(logical(index_vec),:),1);
            end
        end
    end

end

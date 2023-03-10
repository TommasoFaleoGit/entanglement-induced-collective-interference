close all; clearvars; clc;
addpath('P:\Share\Users\Tommaso Faleo\Coding\Matlab Scripts\Collective interference Tommaso\Functions\')

%% Generalities
% parameters input state
R = [2 1 1 2];
phase = [0 0 0];                  %correct # of entries: (n-2)/2 + 2
phase_scan = [-pi/2 5*pi/2];              %insert initial and final collective phase to scan
n_point = 50;                      %number points to scan

N = sum(R);                         %number input particles
n = length(R);                      %number of input (output) modes
%% Single-particle unitary matrix
U_bs = [1 1;
        1 -1]/sqrt(2);
U = kron(eye(n/2),U_bs);

%% Input state: mode occupation and mode assignment lists
E = assignment_list(R,N);

% Normalization factor input state
R_mod = multinomialcoeff(N,R);

% Permutations of the mode occupation list and transversal Σ(R)
[SigmaR, indexR] = transversal(R,N);

%% Output states in terms of the mode occupation and mode assignment lists
S = occupation_list_out(R,n);
F = assignment_list(S,N);

% Normalization factors output states
S_mod = multinomialcoeff(N,S);

%% Internal states
% Basis vector states
i1 = [1 0]';
i2 = [0 1]';
%phase = [pi];

% Internal assignment list
%I = int_state_list_general(N,R);
% I = int_state_list(E,R);
% I_general = int_state_list_general(N,R);
%I_dist = [1 2 1 2];
%[I,I_transv,raw_bar_cI,raw_cI] = int_state_old(R); %% changed 23.08.22 in favor of int_state(R), which considers zeros in R 
[I,I_transv,raw_bar_cI,raw_cI] = int_state(R);
[c_I,bar_c_I] = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase);
%%
I_vec = vec_state(I,i1,i2);
%I_vec_dist = vec_state(I_dist,i1,i2);

% Probability amplitudes
%cI = coeff_int_state_general(R,I,phase,n);
% cI = coeff_int_state(R,I,phase);
%cI_dist = 1;

% Internal state superposition
Omega = superposition(R,SigmaR,indexR,I_transv,c_I,i1,i2);
%Omega_dist = int_vec_state(SigmaR,indexR,I_dist,I_vec_dist,cI_dist,i1,i2);

%% Reduced external matrix
%rho_e = rho_coeff_bar(SigmaR,Omega,R_mod);
rho_e = rho_coeff(SigmaR,Omega,R_mod);
%rho_e_dist = rho_coeff(EpsilonR,Omega_dist,R_mod);
%p = prob_vec_bar(indexR,S_mod,rho_e,U,E,F);
p = prob_vec(indexR,S_mod,rho_e,U,E,F);
index_coinc = find(sum(S>=ones(n,1)',2)==n);
%pc = sum(p(index_coinc))
%p_dist = prob_vec(EpsilonR,S_mod,rho_e_dist,U,E,F);

%% N-fold coincidence vs collective phase
delta_phi = n_point^(-1);
pc_vec = zeros(1/delta_phi,length(index_coinc));
phi = linspace(phase_scan(1),phase_scan(2),1/delta_phi);
phase_add = phase(2:end);
p_matrix = zeros(size(F,1),n_point);

F_c = assignment_list(S(index_coinc,:),N);

WaitMessage = parfor_wait(delta_phi^(-1), 'Waitbar', true);

parfor k=1:delta_phi^(-1)
    phase_iter = [phi(k) phase_add];
    [c_I_iter,bar_c_I_iter] = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase_iter);
    Omega_iter = superposition(R,SigmaR,indexR,I_transv,c_I_iter,i1,i2);
    rho_e_iter = rho_coeff(SigmaR,Omega_iter,R_mod);
    pc_vec(k,:) = prob_vec(indexR,S_mod(index_coinc),rho_e_iter,U,E,F_c);
    p_matrix(:,k) = prob_vec(indexR,S_mod,rho_e_iter,U,E,F);
    WaitMessage.Send;
    pause(0.00001);
end
WaitMessage.Destroy
pc_vec_red = sum(pc_vec,2);

p_check = sum(p_matrix,1);

figure(1)
plot(phi,pc_vec_red,'LineWidth',2)
xlabel('\phi_{coll} (rad)')
ylabel('Four-folds probability')
grid on
set(gca,'XTick',[-pi/2:pi/2:5*pi/2])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})

figure(2)
h = bar3(p_matrix);
xlabel('\phi_{coll}')
ylabel('S')

for k = 1:length(h)
    zdata = h(k).ZData;
    h(k).CData = zdata;
    h(k).FaceColor = 'interp';
end

figure(3)
plot(phi, p_check)
xlabel('\phi_{coll}')
ylabel('p_tot')


%% k-fold coincidences vs collective phase
k = 3;
channels = 1:n;
combchannelskFolds = combinator(length(channels),k,'c');
combchannelskFolds = channels(combchannelskFolds);
indexTot = [];

for j = 1:size(combchannelskFolds,1)
    channels_supp = channels;
    channels_supp(combchannelskFolds(j,:)) = [];
    index_kFolds(j,:) = find(and(sum(S(:,combchannelskFolds(j,:)),2)>=k,sum(S(:,combchannelskFolds(j,:))>0,2)==k))';
    index_kFoldsN(j,:) = find(and(sum(S(:,combchannelskFolds(j,:)),2)>=k,and(sum(S(:,combchannelskFolds(j,:))>0,2)==k,S(:,channels_supp)==0)))';
end
for j = 1:size(index_kFolds,2)
    indexTot = vertcat(indexTot, index_kFolds(:,j));
end
indexTot = unique(indexTot);

%index_4Fold = find(and(S(:,1)>=0,and(S(:,2)>=0,and(S(:,3)>=1,and(S(:,4)>=1,and(S(:,5)>=1,S(:,6)>=1)))))==1);
%index_3Fold = find(and(S(:,1)>=1,and(S(:,2)>=1,and(S(:,3)>=1,S(:,4)==0)))==1);
% %index_3Fold = find(and(S(:,1)>=1,and(S(:,2)>=1,S(:,3)>=1))==1);
% 
%index_kFold = index_4Fold;
F_kFold = assignment_list(S(indexTot,:),N);
pc_kFold = zeros(1/delta_phi,length(indexTot));
kFoldsCoinc = zeros(size(index_kFolds,1),1/delta_phi);
kFoldsNCoinc = zeros(size(index_kFoldsN,1),1/delta_phi);

WaitMessage = parfor_wait(delta_phi^(-1), 'Waitbar', true);

parfor k=1:delta_phi^(-1)
    phase_iter = [phi(k) 0 0 0];
    [c_I_iter,bar_c_I_iter] = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase_iter);
    Omega_iter = superposition(R,SigmaR,indexR,I_transv,c_I_iter,i1,i2);
    rho_e_iter = rho_coeff(SigmaR,Omega_iter,R_mod);
    pc_kFold(k,:) = prob_vec(indexR,S_mod(indexTot),rho_e_iter,U,E,F_kFold);
    WaitMessage.Send;
    pause(0.00001);
end
WaitMessage.Destroy

index = [];
indexN = [];
for j = 1:size(index_kFolds,1)
    for jj = 1:size(index_kFolds,2)
        index = horzcat(index, index_kFolds(j,jj));
    end
    for jj = 1:size(index_kFoldsN,2)
        indexN = horzcat(indexN, index_kFoldsN(j,jj));
    end
    
    for jjj = 1:size(pc_kFold,1)
        kFoldsCoinc(j,jjj) = kFoldsCoinc(j,jjj) + sum(pc_kFold(jjj,find(sum(indexTot==index,2))));
        kFoldsNCoinc(j,jjj) = kFoldsNCoinc(j,jjj) + sum(pc_kFold(jjj,find(sum(indexTot==indexN,2))));
    end
    index = [];
    indexN = [];
end 

figure()
plot(phi,kFoldsCoinc,'LineWidth',2)
title([num2str(k),'-folds'])
grid on
xlabel('\phi_{coll}')
ylabel('kFold probability')
set(gca,'XTick',[-pi/2:pi/2:5*pi/2])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})

figure()
plot(phi,kFoldsNCoinc,'LineWidth',2)
grid on
xlabel('\phi_{coll}')
ylabel('kFold probability')
title([num2str(k),'-folds with negative mask'])
set(gca,'XTick',[-pi/2:pi/2:5*pi/2])
set(gca,'XTickLabel',{'-\pi/2', '0', '\pi/2', '\pi', '3\pi/2', '2\pi', '5\pi/2'})
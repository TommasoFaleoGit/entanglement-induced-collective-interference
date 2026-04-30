% COLLECTIVEINTERFERENCE_POLARIZATION_MODES  Polarisation encoded in extra spatial modes.
%   Equivalent to collectiveInterference, but the polarisation degree of
%   freedom is doubled into 2n spatial modes so the unitary is built directly
%   on a 2n x 2n basis. Useful for handling polarisation-dependent splitting
%   ratios (r_p1, r_p2) and as a cross-check of the native internal-state
%   encoding.
%
%   See also collectiveInterference.

close all; clearvars; clc;
addpath(genpath(fileparts(mfilename('fullpath'))));
%% Generalities
% number of input particles and modes
N = 4;                                  %number input particles
n = 4;                                  %number of input (output) modes
% parameters input state
R = [1 1 1 1];
phase = [0 0 0];

n_points = 50;
r_p1 = 0.57;
t_p1 = 1-r_p1;
r_p2 = 0.43;
t_p2 = 1-r_p2;

% Single-particle unitary matrix
% balanced beam splitter:
% U_bs = [1 0 1 0;
%         0 1 0 1;
%         1 0 -1 0;
%         0 1 0 -1]/sqrt(2);
% unbalanced beam splitter:
U_bs = [sqrt(r_p1) 0 sqrt(t_p1) 0;
        0 sqrt(r_p2) 0 sqrt(t_p2);
        sqrt(t_p1) 0 -sqrt(r_p1) 0;
        0 sqrt(t_p2) 0 -sqrt(r_p2)];
U = kron(eye(n/2),U_bs);

%% Input state: mode occupation and mode assignment lists
E = assignment_list(R,N);
[I,I_transv,raw_bar_cI,raw_cI] = int_state(R);
[~,bar_cI] = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase);


[R_ext,E_ext] = pol_mode(R,I_transv);

% Normalization factor input state
R_mod = multinomialcoeff(N,R_ext);

% Permutations of the mode occupation list and transversal Σ(R)
[SigmaR, indexR] = transversal_pol_mode(R_ext,N);

%% Output states in terms of the mode occupation and mode assignment lists
S = occupation_list_out_pol(R,2*n);
F = assignment_list(S,N);

% Normalization factors output states
S_mod = multinomialcoeff(N,S);

%% Evaluation probabilities
%p = prob(R_mod,S_mod,bar_cI,U,indexR,E_ext,F);

%% Evaluation coincidences with different phases
index = 1:2:(size(S,2)-1);
S_red = S(:,index)+S(:,index+1);
[S_red_unique, c_S_red, c_S_red_unique] = unique(S_red,'rows');
index_coinc = find(prod(S_red>0,2)==1);
index_nocoinc = find(prod(S_red>0,2)==0);
p_matrix = zeros(size(S,1),n_points);
p_red = zeros(size(S_red_unique,1),n_points);

F_c = assignment_list(S(index_coinc,:),N);

phi = linspace(0,2*pi,n_points);
pc = zeros(length(phi),1);

WaitMessage = parfor_wait(length(phi), 'Waitbar', false);

parfor k = 1:length(phi)
    phase_iter = [phi(k) 0 0];
    [cI_iter,bar_cI_iter] = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase_iter);
    p_iter = prob(R_mod,S_mod(index_coinc),bar_cI_iter,U,indexR,E_ext,F_c);
    p_matrix(:,k) = prob(R_mod,S_mod,bar_cI_iter,U,indexR,E_ext,F);
    pc(k) = sum(p_iter);

    WaitMessage.Send;
    pause(0.00001);
end
WaitMessage.Destroy

p_tot = sum(p_matrix,1);

figure()
plot(phi,pc,'o')
xlabel('\phi_{coll}')
ylabel('p_c')

figure()
plot(phi,p_tot,'o')
xlabel('\phi_{coll}')
ylabel('p_tot')

for k = 1:length(c_S_red)
    indexS = find(c_S_red_unique==c_S_red_unique(c_S_red(k)));
    p_red(k,:) = sum(p_matrix(indexS,:),1);    
end

figure()
h = bar3(p_red);
xlabel('\phi_{coll}')
ylabel('S')

for k = 1:length(h)
    zdata = h(k).ZData;
    h(k).CData = zdata;
    h(k).FaceColor = 'interp';
end



% %% Evaluation lower k-order interference
% k = 5;
% %index_kFold = find(sum(S_red>0,2)==k);
% %index_5Fold = find(and(S_red(:,1)>=1,and(S_red(:,2)>=1,and(S_red(:,3)==0,and(S_red(:,4)>=1,and(S_red(:,5)>=1,S_red(:,6)>=1)))))==1);
% index_3Fold = find(and(S_red(:,1)>=1,and(S_red(:,2)>=1,and(S_red(:,3)>=1,S_red(:,4)==0)))==1);
% 
% index_kFold = index_3Fold;
% F_kFold = assignment_list(S(index_kFold,:),N);
% 
% p_kFold = zeros(length(phi),1);
% 
% WaitMessage = parfor_wait(length(phi), 'Waitbar', false);
% 
% parfor k = 1:length(phi)
%     phase_iter = [phi(k) 0 0];
%     [~,bar_cI_iter] = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase_iter);
%     p_iter = prob(R_mod,S_mod(index_kFold),bar_cI_iter,U,indexR,E_ext,F_kFold);
%     p_kFold(k) = sum(p_iter);
% 
%     WaitMessage.Send;
%     pause(0.00001);
% end
% WaitMessage.Destroy
% 
% figure()
% plot(phi,p_kFold,'o')
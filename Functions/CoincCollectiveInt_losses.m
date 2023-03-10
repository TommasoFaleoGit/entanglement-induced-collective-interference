function [pc_vec_red,phi] = CoincCollectiveInt_losses(R,phi_min,phi_max,eta_in,eta_out,n_point)
    
    n = length(R);
    N = sum(R);

    if n==2
        phase = 0;
    else
        phase = [0 zeros(1,(n-2)/2) 0];
    end

    % Single-particle unitary matrix
    U = unitary_losses(n,eta_in,eta_out);
    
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
    % Basis vector states
    i1 = [1 0]';
    i2 = [0 1]';

    % Internal assignment list and vector state
%     I = int_state_list_general(N,R);    
%     I_vec = vec_state(I,i1,i2);
    [I,I_transv,raw_bar_cI,raw_cI] = int_state(R);
    [c_I,bar_c_I] = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase);

    % Coincidence index
    index_coinc = find(sum(S_reduced>=ones(n,1)',2)==n);

    % k(<n)-fold coincidence index
%     comb_threeFolds = nchoosek((1:length(R)),3);
%     comb_twoFolds = nchoosek((1:length(R)),2);
%     index_twoFolds = {};
%     index_twoFoldsN = {};
%     for k = 1:size(comb_threeFolds,1)
%         index_threeFolds(k,:) = find(and(S(:,comb_threeFolds(k,1))>=1,and(S(:,comb_threeFolds(k,2))>=1,S(:,comb_threeFolds(k,3))>=1)))';
%         index_threeFoldsN(k,:) = find(and(S(:,comb_threeFolds(k,1))+S(:,comb_threeFolds(k,2))+S(:,comb_threeFolds(k,3))==n,and(S(:,comb_threeFolds(k,1))>=1,and(S(:,comb_threeFolds(k,2))>=1,S(:,comb_threeFolds(k,3))>=1))))';
%     end
%     for k = 1:size(comb_twoFolds,1)
%         index_twoFolds = vertcat(index_twoFolds, num2str(find(and(S(:,comb_twoFolds(k,1))>=1,S(:,comb_twoFolds(k,2))>=1))'));
%         index_twoFoldsN = vertcat(index_twoFoldsN, num2str(find(and(S(:,comb_twoFolds(k,1))+S(:,comb_twoFolds(k,2))==n,and(S(:,comb_twoFolds(k,1))>=1,S(:,comb_twoFolds(k,2))>=1)))'));
%     end

    % n-fold coincidence vs collective phase
    delta_phi = n_point^(-1);
    p_matrix = zeros(size(F,1),1/delta_phi);
    pc = zeros(1/delta_phi,length(index_coinc));
%     pc_threeFolds = zeros(1/delta_phi,length(index_threeFolds));
%     pc_threeFoldsN = zeros(1/delta_phi,length(index_threeFoldsN));
%     pc_twoFolds = zeros(1/delta_phi,length(index_twoFolds));
%     pc_twoFoldsN = zeros(1/delta_phi,length(index_twoFoldsN));
    phi = linspace(phi_min,phi_max,1/delta_phi);
    
    F_c = assignment_list(S(index_coinc,:),N);
    
    WaitMessage = parfor_wait(delta_phi^(-1), 'Waitbar', true);
    
    parfor k=1:delta_phi^(-1)
        phase_iter = [phi(k) zeros(1,n-2)];
        c_I_iter = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase_iter);
        Omega_iter = superposition(R,SigmaR,indexR,I_transv,c_I_iter,i1,i2);
        rho_e_iter = rho_coeff(SigmaR,Omega_iter,R_mod);
        pc(k,:) = prob_vec(indexR,S_mod(index_coinc),rho_e_iter,U,E,F_c);
        p_matrix(:,k) = prob_vec(indexR,S_mod,rho_e_iter,U,E,F);
        WaitMessage.Send;
        pause(0.00001);
    end
    WaitMessage.Destroy

    % Devi trovare pc e le varie combinazioni di 2 and 3-folds
    pc_vec_red = sum(pc,2);
    
    figure()
    plot(phi,pc_vec_red,'o')
    xlabel('\phi_{coll}')
    ylabel(['Probability ',num2str(n),'-fold coincidences'])
    title('')
end
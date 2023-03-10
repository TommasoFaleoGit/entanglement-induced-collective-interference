function [pc_fourFolds,pc_threeFoldsN,pc_threeFolds,pc_twoFoldsN,pc_twoFolds,phi] = CoincCollectiveInt_losseskFold(R,phi_min,phi_max,eta_in,eta_out,n_point)
    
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
    [~,I_transv,raw_bar_cI,raw_cI] = int_state(R);
    [~,~] = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase);
    
    % Coincidence index
    index_coinc = find(sum(S_reduced>=ones(n,1)',2)==n);
    
    % k(<n)-fold coincidence index
    comb_threeFolds = nchoosek((1:length(R)),3);
    comb_twoFolds = nchoosek((1:length(R)),2);
    channels = 1:length(R);
    index_twoFolds = {};
    index_twoFoldsN = {};
    index_twoFoldsCounter = [];
    index_twoFoldsNCounter = [];

    for k = 1:size(comb_threeFolds,1)
        channels_supp = channels(and(channels~=comb_threeFolds(k,1),and(channels~=comb_threeFolds(k,2),channels~=comb_threeFolds(k,3))));
        index_threeFolds(k,:) = find(and(S_reduced(:,comb_threeFolds(k,1))>=1,and(S_reduced(:,comb_threeFolds(k,2))>=1,S_reduced(:,comb_threeFolds(k,3))>=1)))';
        index_threeFoldsN(k,:) = find(and(S_reduced(:,comb_threeFolds(k,1))+S_reduced(:,comb_threeFolds(k,2))+S_reduced(:,comb_threeFolds(k,3))>=3,and(S_reduced(:,comb_threeFolds(k,1))>=1,and(S_reduced(:,comb_threeFolds(k,2))>=1,and(S_reduced(:,comb_threeFolds(k,3))>=1,S_reduced(:,channels_supp)==0)))))';
    end
    for k = 1:size(comb_twoFolds,1)
        channels_supp = channels(and(channels~=comb_twoFolds(k,1),channels~=comb_twoFolds(k,2)));
        if ~isempty([num2str(find(and(S_reduced(:,comb_twoFolds(k,1))>=1,S_reduced(:,comb_twoFolds(k,2))>=1))')])
            index_twoFolds = vertcat(index_twoFolds, [num2str(find(and(S_reduced(:,comb_twoFolds(k,1))>=1,S_reduced(:,comb_twoFolds(k,2))>=1))')]);
            index_twoFoldsCounter = horzcat(index_twoFoldsCounter,k);
        end
        if ~isempty([num2str(find(and(S_reduced(:,channels_supp(1))+S_reduced(:,channels_supp(2))==0,and(S_reduced(:,comb_twoFolds(k,1))+S_reduced(:,comb_twoFolds(k,2))>=2,and(S_reduced(:,comb_twoFolds(k,1))>=1,S_reduced(:,comb_twoFolds(k,2))>=1))))')])
            index_twoFoldsN = vertcat(index_twoFoldsN, [num2str(find(and(S_reduced(:,channels_supp(1))+S_reduced(:,channels_supp(2))==0,and(S_reduced(:,comb_twoFolds(k,1))+S_reduced(:,comb_twoFolds(k,2))>=2,and(S_reduced(:,comb_twoFolds(k,1))>=1,S_reduced(:,comb_twoFolds(k,2))>=1))))')]);
            index_twoFoldsNCounter = horzcat(index_twoFoldsNCounter,k);
        end
    end
    
    % putting together all indexes
    index_p_matrix = index_coinc;
    for k = 1:size(index_threeFolds,1)
        index_p_matrix = vertcat(index_p_matrix,index_threeFolds(k,:)');
    end
    for k = 1:size(index_twoFolds,1)
        index_p_matrix = vertcat(index_p_matrix,str2num(cell2mat(index_twoFolds(k,:)))');
    end
    
    index_p_matrix = unique(index_p_matrix);
    
    % n-fold coincidence vs collective phase
    delta_phi = n_point^(-1);

    pc_threeFolds = zeros(1/delta_phi,size(comb_threeFolds,1))';
    pc_threeFoldsN = zeros(1/delta_phi,size(comb_threeFolds,1))';
    pc_twoFolds = zeros(1/delta_phi,size(comb_twoFolds,1))';
    pc_twoFoldsN = zeros(1/delta_phi,size(comb_twoFolds,1))';
    phi = linspace(phi_min,phi_max,1/delta_phi);
    
    F_c = assignment_list(S(index_coinc,:),N);
    F_p_matrix = assignment_list(S(index_p_matrix,:),N);
    p_matrix = zeros(size(F_p_matrix,1),1/delta_phi);
    
    WaitMessage = parfor_wait(delta_phi^(-1), 'Waitbar', true);
    
    parfor k=1:delta_phi^(-1)
        phase_iter = [phi(k) zeros(1,n-2)];
        c_I_iter = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase_iter);
        Omega_iter = superposition(R,SigmaR,indexR,I_transv,c_I_iter,i1,i2);
        rho_e_iter = rho_coeff(SigmaR,Omega_iter,R_mod);
        %pc(k,:) = prob_vec(indexR,S_mod(index_coinc),rho_e_iter,U,E,F_c);
        p_matrix(:,k) = prob_vec(indexR,S_mod(index_p_matrix),rho_e_iter,U,E,F_p_matrix);
        WaitMessage.Send;
        pause(0.00001);
    end
    WaitMessage.Destroy
    
    % extracting the two/three/four-folds
    pc_fourFolds = sum(p_matrix(logical(sum(index_p_matrix==index_coinc',2)),:),1);
 
    for k = 1:size(index_threeFolds,1)
        pc_threeFolds(k,:) = sum(p_matrix(logical(sum(index_p_matrix==index_threeFolds(k,:),2)),:),1);
        pc_threeFoldsN(k,:) = sum(p_matrix(logical(sum(index_p_matrix==index_threeFoldsN(k,:),2)),:),1);
    end
    for k = index_twoFoldsCounter
        pc_twoFolds(k,:) = sum(p_matrix(logical(sum(index_p_matrix==str2num(cell2mat(index_twoFolds(k == index_twoFoldsCounter,1))),2)),:),1); 
    end
    for k = index_twoFoldsNCounter
        pc_twoFoldsN(k,:) = sum(p_matrix(logical(sum(index_p_matrix==str2num(cell2mat(index_twoFoldsN(k == index_twoFoldsNCounter,1))),2)),:),1); 
    end
    
    
    figure()
    plot(phi,pc_fourFolds,'o')
    xlabel('\phi_{coll}')
    ylabel(['Probability ',num2str(n),'-fold coincidences'])
    
%     figure()
%     plot(phi,pc_threeFoldsN)
%     xlabel('\phi_{coll}')
%     ylabel(['Probability ',num2str(n-1),'-fold coincidences negative mask'])
%     legend(['ch. ',num2str(comb_threeFolds(1,:))], ['ch. ',num2str(comb_threeFolds(2,:))], ['ch. ',num2str(comb_threeFolds(3,:))], ['ch. ',num2str(comb_threeFolds(4,:))])
%     
%     figure()
%     plot(phi,pc_twoFolds)
%     xlabel('\phi_{coll}')
%     ylabel(['Probability ',num2str(n-2),'-fold coincidences'])
%     legend(['ch. ',num2str(comb_twoFolds(1,:))] , ['ch. ',num2str(comb_twoFolds(2,:))], ['ch. ',num2str(comb_twoFolds(3,:))], ['ch. ',num2str(comb_twoFolds(4,:))], ['ch. ',num2str(comb_twoFolds(5,:))], ['ch. ',num2str(comb_twoFolds(6,:))])
%     
%     figure()
%     plot(phi,pc_twoFoldsN)
%     xlabel('\phi_{coll}')
%     ylabel(['Probability ',num2str(n-2),'-fold coincidences negative mask'])
%     legend(['ch. ',num2str(comb_twoFolds(1,:))] , ['ch. ',num2str(comb_twoFolds(2,:))], ['ch. ',num2str(comb_twoFolds(3,:))], ['ch. ',num2str(comb_twoFolds(4,:))], ['ch. ',num2str(comb_twoFolds(5,:))], ['ch. ',num2str(comb_twoFolds(6,:))])
end
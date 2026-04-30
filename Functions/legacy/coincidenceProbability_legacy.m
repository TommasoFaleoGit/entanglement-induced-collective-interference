function p = coincidenceProbability_legacy(R,phi_min,phi_max,eta_in,eta_out,nu_bs,n_point,nu_tomos,entangledState)
% COINCIDENCEPROBABILITY_LEGACY  Snapshot of the original local function from
%   ParametersEstimation.m. Kept solely for numerical comparison against
%   Functions/coincidenceProbability.m. See test_coincidenceProbability.m.

    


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
    indexList = Indexing_legacy(Q,combdetectorsFourFolds,combdetectorsThreeFolds,combdetectorsTwoFolds,detectors);
    
    % Probabilities
    p = ProbEval_legacy(p_in,U_tomos,D_ext,n,D_mod,SigmaD,J,Q_mod,K,indexList);

end

%% Index coincidences
function indexList = Indexing_legacy(Q, combdetectorsFourFolds, combdetectorsThreeFolds, combdetectorsTwoFolds, detectors)
    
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
function p = ProbEval_legacy(p_matrix,U_tomos,D_ext,n,D_mod,SigmaD,J,Q_mod,K,indexList)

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

function p = OutputProbabilities_legacy(p_matrix,U_tomos,D_ext,n,D_mod,SigmaD,J,Q_mod,K,indexList)
% Legacy implementation kept for numerical comparison. See test_indexing_pipeline.m.

    p = struct('AllOutEvents',[],'ProbabilityIn',[],'ProbabilityOut',[], ...
        'FourFoldsEvents',[],'FourFoldsProbability',[],'FourFoldsNEvents',[],'FourFoldsNProbability',[],'FourFoldsTot',[], 'FourFoldsNTot',[], ...
        'ThreeFoldsEvents',[],'ThreeFoldsProbability',[],'ThreeFoldsNEvents',[],'ThreeFoldsNProbability',[],'ThreeFoldsTot',[], 'ThreeFoldsNTot',[], ...
        'TwoFoldsEvents',[],'TwoFoldsProbability',[],'TwoFoldsNEvents',[],'TwoFoldsNProbability',[],'TwoFoldsTot',[], 'TwoFoldsNTot',[]);

    combTomoThreeFolds = combinator(size(U_tomos,1)/2,3,'c');
    combTomoTwoFolds = combinator(size(U_tomos,1)/2,2,'c');
    [~, combdetectorsThreeFolds, combdetectorsTwoFolds] = channel_combination(D_ext,n);
    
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

end
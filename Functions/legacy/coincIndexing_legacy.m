function indexList = coincIndexing_legacy(Q, combdetectorsFourFolds, combdetectorsThreeFolds, combdetectorsTwoFolds, detectors)
% Legacy implementation kept for numerical comparison. See test_indexing_pipeline.m.

    indexList = struct('AllIndex',[],'indexFourFolds',{},'indexFourFoldsN',{},'indexFourFoldsCounter',[],'indexFourFoldsNCounter',[], ...
    'indexThreeFolds',{},'indexThreeFoldsN',{},'indexThreeFoldsCounter',[],'indexThreeFoldsNCounter',[], ...
    'indexTwoFolds',{},'indexTwoFoldsN',{},'indexTwoFoldsCounter',[],'indexTwoFoldsNCounter',[]);
    
    index = [];

    for j = 1:length(Q)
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
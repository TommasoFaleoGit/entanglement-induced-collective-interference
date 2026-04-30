function indexList = coincIndexing(Q, combdetectorsFourFolds, combdetectorsThreeFolds, combdetectorsTwoFolds, detectors)
% COINCINDEXING  Build per-state logical event-masks for tomography readout.
%   For each state j, returns the L_j x nCombo logical matrices
%       indexList(j).fourFoldsMask  (L_j x nFourFoldsCombos)
%       indexList(j).fourFoldsNMask (L_j x nFourFoldsCombos)  [negative-mask variant]
%       indexList(j).threeFoldsMask (L_j x nThreeFoldsCombos)
%       indexList(j).threeFoldsNMask
%       indexList(j).twoFoldsMask
%       indexList(j).twoFoldsNMask
%   where L_j = size(Q(j).OccupationList, 1).
%
%   indexList(j).AllIndex is the union of row indices that contribute to
%   any 4/3/2-fold mask.
%
%   Mathematically equivalent to coincIndexing_legacy.m, but the events
%   for each detector combination are stored as a logical mask instead of
%   a cell-of-row-vectors. Removes ~1 M num2str empty-checks per call and
%   eliminates the 5.9 M cell2mat unwrappings on the consumer side.

    nState = length(Q);
    nFour  = size(combdetectorsFourFolds,  1);
    nThree = size(combdetectorsThreeFolds, 1);
    nTwo   = size(combdetectorsTwoFolds,   1);

    % Precompute the "support" detector list for each combination once
    suppFour  = cell(nFour, 1);
    suppThree = cell(nThree, 1);
    suppTwo   = cell(nTwo, 1);
    for k = 1:nFour
        suppFour{k}  = setdiff(detectors, combdetectorsFourFolds(k,:));
    end
    for k = 1:nThree
        suppThree{k} = setdiff(detectors, combdetectorsThreeFolds(k,:));
    end
    for k = 1:nTwo
        suppTwo{k}   = setdiff(detectors, combdetectorsTwoFolds(k,:));
    end

    indexList = repmat(struct( ...
        'AllIndex',        [], ...
        'fourFoldsMask',   [], 'fourFoldsNMask',  [], ...
        'threeFoldsMask',  [], 'threeFoldsNMask', [], ...
        'twoFoldsMask',    [], 'twoFoldsNMask',   []), 1, nState);

    for j = 1:nState
        Qj = Q(j).OccupationList;
        L  = size(Qj, 1);
        nz = (Qj >= 1);                      % L x nDetectors logical

        m4  = false(L, nFour);
        m4N = false(L, nFour);
        for k = 1:nFour
            cols = combdetectorsFourFolds(k, :);
            m4(:, k) = all(nz(:, cols), 2);
            supp = suppFour{k};
            if isempty(supp)
                m4N(:, k) = m4(:, k);
            else
                m4N(:, k) = m4(:, k) & all(Qj(:, supp) == 0, 2);
            end
        end

        m3  = false(L, nThree);
        m3N = false(L, nThree);
        for k = 1:nThree
            cols = combdetectorsThreeFolds(k, :);
            m3(:, k) = all(nz(:, cols), 2);
            supp = suppThree{k};
            if isempty(supp)
                m3N(:, k) = m3(:, k);
            else
                m3N(:, k) = m3(:, k) & all(Qj(:, supp) == 0, 2);
            end
        end

        m2  = false(L, nTwo);
        m2N = false(L, nTwo);
        for k = 1:nTwo
            cols = combdetectorsTwoFolds(k, :);
            m2(:, k) = all(nz(:, cols), 2);
            supp = suppTwo{k};
            if isempty(supp)
                m2N(:, k) = m2(:, k);
            else
                m2N(:, k) = m2(:, k) & all(Qj(:, supp) == 0, 2);
            end
        end

        indexList(j).fourFoldsMask  = m4;
        indexList(j).fourFoldsNMask = m4N;
        indexList(j).threeFoldsMask = m3;
        indexList(j).threeFoldsNMask = m3N;
        indexList(j).twoFoldsMask   = m2;
        indexList(j).twoFoldsNMask  = m2N;

        % AllIndex: rows of Qj that contribute to any 4/3/2-fold mask
        indexList(j).AllIndex = find(any(m4, 2) | any(m3, 2) | any(m2, 2));
    end
end

function p = OutputProbabilities(p_matrix,U_tomos,D_ext,n,D_mod,SigmaD,J,Q_mod,K,indexList)
% OUTPUTPROBABILITIES  Tomography-stage output probabilities and N/3/2-fold totals.
%   Mathematically equivalent to OutputProbabilities_legacy.m, but consumes
%   logical event-masks (see coincIndexing.m) instead of cell-of-row-vector
%   index lists, eliminating the 5.9 M cell2mat unwrappings per call at N=8.

    p = struct('AllOutEvents',[],'ProbabilityIn',[],'ProbabilityOut',[], ...
        'FourFoldsProbability',[],'FourFoldsNProbability',[],'FourFoldsTot',[], 'FourFoldsNTot',[], ...
        'ThreeFoldsProbability',[],'ThreeFoldsNProbability',[],'ThreeFoldsTot',[], 'ThreeFoldsNTot',[], ...
        'TwoFoldsProbability',[],'TwoFoldsNProbability',[],'TwoFoldsTot',[], 'TwoFoldsNTot',[]);

    combTomoThreeFolds = combinator(size(U_tomos,1)/2,3,'c');
    combTomoTwoFolds   = combinator(size(U_tomos,1)/2,2,'c');
    [~, combdetectorsThreeFolds, combdetectorsTwoFolds] = channel_combination(D_ext,n);

    % Map each tomo-triple/pair to the list of detector-triples/pairs it
    % aggregates over (same indirection as in the legacy code).
    indexTomoDetectThreeFolds = build_tomo_detect_map(combTomoThreeFolds, combdetectorsThreeFolds, 3);
    indexTomoDetectTwoFolds   = build_tomo_detect_map(combTomoTwoFolds,   combdetectorsTwoFolds,   2);

    nState = length(D_mod);
    nPhase = size(p_matrix, 2);
    dimU   = size(U_tomos, 1);

    % U_tomos(F,Emu) * conj(U_tomos(F,Emu)) = |U_tomos(F,Emu)|^2 — precompute the
    % squared-magnitude matrix once so the inner ProbabilityOut loop only does
    % real arithmetic.
    Mtomos = U_tomos .* conj(U_tomos);

    p(1).FourFoldsTot   = 0;
    p(1).FourFoldsNTot  = 0;
    p(1).ThreeFoldsTot  = zeros(size(combTomoThreeFolds, 1), nPhase);
    p(1).ThreeFoldsNTot = zeros(size(combTomoThreeFolds, 1), nPhase);
    p(1).TwoFoldsTot    = zeros(size(combTomoTwoFolds, 1),   nPhase);
    p(1).TwoFoldsNTot   = zeros(size(combTomoTwoFolds, 1),   nPhase);

    for j = 1:nState
        % --- Build ProbabilityOut: row k corresponds to the k-th output Fock event of state j
        F = cell2mat(K(j).AssignmentList);
        N = size(F, 2);
        r = size(F, 1);

        ProbabilityIn = p_matrix(j, :);

        % Hoist perm out of the (k, kk) double loop: Emu_all(kk, :) depends
        % only on (j, kk), not on k.
        IndexTransvJ = SigmaD(j).IndexTransversal;
        nKK          = size(IndexTransvJ, 1);
        Jj           = cell2mat(J(j, :));        % cached once per j
        Emu_all      = zeros(nKK, N);
        for kk = 1:nKK
            Emu_all(kk, :) = perm(IndexTransvJ, Jj, kk);
        end

        % Vectorised inner kernel:
        %   sum_vec(k) = sum_kk prod_n Mtomos(F(k,n), Emu_all(kk,n))
        % is a row-wise quadratic form on the |F| x nKK matrix
        %   A(k, kk) = prod_n Mtomos(F(k,n), Emu_all(kk,n)).
        A = ones(r, nKK);
        for nn = 1:N
            rowIdx = F(:, nn);                     % r x 1
            colIdx = Emu_all(:, nn).';             % 1 x nKK
            idx    = rowIdx + (colIdx - 1) * dimU; % r x nKK
            A      = A .* Mtomos(idx);
        end
        sum_vec        = sum(A, 2);                                    % r x 1
        prefactor      = Q_mod(j).Cardinality(:) ./ D_mod(j);          % r x 1
        ProbabilityOut = (prefactor .* sum_vec) * ProbabilityIn;       % r x nPhase

        p(j).AllOutEvents  = indexList(j).AllIndex;
        p(j).ProbabilityIn  = ProbabilityIn;
        p(j).ProbabilityOut = ProbabilityOut;

        % --- FOUR-FOLDS (one tomo-quadruple = one detector-quadruple, no aggregation)
        m4  = indexList(j).fourFoldsMask;       % r x nFour
        m4N = indexList(j).fourFoldsNMask;
        nFour = size(m4, 2);

        if any(m4(:))
            FFP = zeros(nFour, nPhase);
            for k = 1:nFour
                mk = m4(:, k);
                if any(mk)
                    FFP(k, :) = sum(ProbabilityOut(mk, :), 1);
                end
            end
            p(j).FourFoldsProbability = FFP;
            p(1).FourFoldsTot = p(1).FourFoldsTot + sum(FFP, 1);
        else
            p(j).FourFoldsProbability = 0;
        end

        if any(m4N(:))
            FFNP = zeros(nFour, nPhase);
            for k = 1:nFour
                mk = m4N(:, k);
                if any(mk)
                    FFNP(k, :) = sum(ProbabilityOut(mk, :), 1);
                end
            end
            p(j).FourFoldsNProbability = FFNP;
            p(1).FourFoldsNTot = p(1).FourFoldsNTot + sum(FFNP, 1);
        else
            p(j).FourFoldsNProbability = 0;
        end

        % --- THREE-FOLDS (aggregate per-detector-triple within each tomo-triple)
        m3  = indexList(j).threeFoldsMask;
        m3N = indexList(j).threeFoldsNMask;
        nTomoThree = size(indexTomoDetectThreeFolds, 1);
        nDetThree  = size(m3, 2);
        TFP  = zeros(nDetThree, nPhase);
        TFNP = zeros(nDetThree, nPhase);
        for k = 1:nTomoThree
            detList = indexTomoDetectThreeFolds(k, :);
            if any(any(m3(:, detList)))
                contrib = zeros(1, nPhase);
                for kk = detList
                    mk = m3(:, kk);
                    if any(mk)
                        s = sum(ProbabilityOut(mk, :), 1);
                        TFP(kk, :) = s;
                        contrib    = contrib + s;
                    end
                end
                p(1).ThreeFoldsTot(k, :) = p(1).ThreeFoldsTot(k, :) + contrib;
            end
            if any(any(m3N(:, detList)))
                contrib = zeros(1, nPhase);
                for kk = detList
                    mk = m3N(:, kk);
                    if any(mk)
                        s = sum(ProbabilityOut(mk, :), 1);
                        TFNP(kk, :) = s;
                        contrib     = contrib + s;
                    end
                end
                p(1).ThreeFoldsNTot(k, :) = p(1).ThreeFoldsNTot(k, :) + contrib;
            end
        end
        p(j).ThreeFoldsProbability  = TFP;
        p(j).ThreeFoldsNProbability = TFNP;

        % --- TWO-FOLDS (same shape as three-folds)
        m2  = indexList(j).twoFoldsMask;
        m2N = indexList(j).twoFoldsNMask;
        nTomoTwo = size(indexTomoDetectTwoFolds, 1);
        nDetTwo  = size(m2, 2);
        TwFP  = zeros(nDetTwo, nPhase);
        TwFNP = zeros(nDetTwo, nPhase);
        for k = 1:nTomoTwo
            detList = indexTomoDetectTwoFolds(k, :);
            if any(any(m2(:, detList)))
                contrib = zeros(1, nPhase);
                for kk = detList
                    mk = m2(:, kk);
                    if any(mk)
                        s = sum(ProbabilityOut(mk, :), 1);
                        TwFP(kk, :) = s;
                        contrib     = contrib + s;
                    end
                end
                p(1).TwoFoldsTot(k, :) = p(1).TwoFoldsTot(k, :) + contrib;
            end
            if any(any(m2N(:, detList)))
                contrib = zeros(1, nPhase);
                for kk = detList
                    mk = m2N(:, kk);
                    if any(mk)
                        s = sum(ProbabilityOut(mk, :), 1);
                        TwFNP(kk, :) = s;
                        contrib      = contrib + s;
                    end
                end
                p(1).TwoFoldsNTot(k, :) = p(1).TwoFoldsNTot(k, :) + contrib;
            end
        end
        p(j).TwoFoldsProbability  = TwFP;
        p(j).TwoFoldsNProbability = TwFNP;
    end
end

function indexTomoDetect = build_tomo_detect_map(combTomo, combdetectors, nFold)
% For each tomo-tuple in combTomo, list the rows of combdetectors that fall
% within it. Each tomo-channel = 2 adjacent detectors, so a k-fold tomo
% pattern maps to 2^k detector patterns. Mirrors the legacy block exactly,
% including the iteration order (which is already ascending by construction).
    nTomo = size(combTomo, 1);
    indexTomoDetect = zeros(nTomo, 2^nFold);
    for k = 1:nTomo
        idx = 1;
        if nFold == 3
            v1 = [2*combTomo(k,1)-1, 2*combTomo(k,1)];
            v2 = [2*combTomo(k,2)-1, 2*combTomo(k,2)];
            v3 = [2*combTomo(k,3)-1, 2*combTomo(k,3)];
            for j = v1
                for l = v2
                    for m = v3
                        indexTomoDetect(k, idx) = find(all([j l m] == combdetectors, 2), 1);
                        idx = idx + 1;
                    end
                end
            end
        elseif nFold == 2
            v1 = [2*combTomo(k,1)-1, 2*combTomo(k,1)];
            v2 = [2*combTomo(k,2)-1, 2*combTomo(k,2)];
            for j = v1
                for l = v2
                    indexTomoDetect(k, idx) = find(all([j l] == combdetectors, 2), 1);
                    idx = idx + 1;
                end
            end
        else
            error('build_tomo_detect_map only handles nFold = 2 or 3');
        end
    end
end

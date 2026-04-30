function p = coincidenceProbability(R, phi_min, phi_max, eta_in, eta_out, nu_bs, n_point, nu_tomos, entangledState)
% COINCIDENCEPROBABILITY  Per-R coincidence probability struct used by ParametersEstimation.
%   Drop-in replacement for the local coincidenceProbability that lived
%   inside ParametersEstimation.m. Two structural changes vs. the legacy:
%
%   F1: calls the optimised global coincIndexing / OutputProbabilities
%       instead of stale local copies (Indexing / ProbEval).
%
%   F2: caches every R-dependent precompute in a persistent map keyed by R,
%       so the optimiser pays the combinatorial setup cost only once per
%       distinct R rather than on every fitness evaluation.
%
%   The returned struct exposes the same externally-visible fields the
%   legacy did: FourFoldsTot, FourFoldsNTot, ThreeFoldsTot, ThreeFoldsNTot,
%   TwoFoldsTot, TwoFoldsNTot, SinglesTot. (The global OutputProbabilities
%   does not compute SinglesTot, so we add it here.)

    persistent cache
    if isempty(cache)
        cache = containers.Map('KeyType', 'char', 'ValueType', 'any');
    end

    key = sprintf('%d ', R);
    if ~isKey(cache, key)
        cache(key) = build_R_precompute(R);
    end
    pre = cache(key);

    n = pre.n;
    N = pre.N;
    i1 = [1; 0];
    i2 = [0; 1];

    % Phase setup (entangledState-dependent, fixed for the optimiser)
    if n == 2
        phase = 0;
    else
        if strcmp(entangledState, 'psi_minus')
            phase = [0 pi*ones(1,(n-2)/2) 0];
        elseif strcmp(entangledState, 'psi_plus')
            phase = [0 zeros(1,(n-2)/2) 0];
        else
            error('coincidenceProbability:badState', ...
                'entangledState must be ''psi_plus'' or ''psi_minus''');
        end
    end

    % --- Parameter-dependent quantities (recomputed every call)
    U       = unitary_losses(n, eta_in, eta_out, nu_bs);
    U_tomos = unitary_tomos(n, nu_tomos);

    % --- Phase scan
    delta_phi = n_point^(-1);
    nPhase    = round(1 / delta_phi);
    phi       = linspace(phi_min, phi_max, nPhase);

    p_matrix = zeros(size(pre.F, 1), nPhase);
    for k = 1:nPhase
        phase_iter   = [phi(k), phase(2:end)];
        c_I_iter     = phaseAddition(R, pre.I_transv, pre.raw_cI, pre.raw_bar_cI, phase_iter);
        Omega_iter   = superposition(R, pre.SigmaR, pre.indexR, pre.I_transv, c_I_iter, i1, i2);
        rho_e_iter   = rho_coeff(pre.SigmaR, Omega_iter, pre.R_mod);
        p_matrix(:, k) = prob_vec(pre.indexR, pre.S_mod, rho_e_iter, U, pre.E, pre.F);
    end

    % --- Tomography stage (uses the cached R-only quantities)
    p_in = p_matrix(pre.tomoKeepIdx, :);
    p    = OutputProbabilities(p_in, U_tomos, pre.D_ext, n, pre.D_mod, pre.SigmaD, pre.J, pre.Q_mod, pre.K, pre.indexList);

    % --- SinglesTot (the global OutputProbabilities does not compute it)
    p = addSinglesTot(p, pre.singlesMask, pre.D_mod);
end

function pre = build_R_precompute(R)
% Compute every R-dependent quantity once. Stored in the persistent cache
% on the first call for this R; reused thereafter.

    n     = length(R);
    N     = sum(R);
    R_ext = mode_occupation_losses(n, R);

    E       = assignment_list(R_ext, N);
    R_mod   = multinomialcoeff(N, R_ext);
    [SigmaR, indexR] = transversal(R_ext, N);

    S         = occupation_list_out(R_ext, n);
    F         = assignment_list(S, N);
    S_reduced = reduced_out_events(n, S);
    S_mod     = multinomialcoeff(N, S);

    [~, I_transv, raw_bar_cI, raw_cI] = int_state(R);

    % Tomography precompute: keep rows of D = S_reduced that are not all zero.
    keepIdx = find(sum(S_reduced == 0, 2) ~= size(S_reduced, 2));
    D       = S_reduced(keepIdx, :);

    D_ext   = mode_occupation_tomos(D);
    J       = assignment_list_tomos(D_ext);
    D_mod   = multinomialcoeff_tomos(D_ext);
    SigmaD  = transversal_tomos(D_ext);
    Q       = occupation_list_out_tomos(D_ext, n);
    K       = assignment_list_tomos(Q);
    Q_mod   = multinomialcoeff_tomos(Q);

    [combFour, combThree, combTwo] = channel_combination(D_ext, n);
    detectors = 1:size(D_ext, 2);
    indexList = coincIndexing(Q, combFour, combThree, combTwo, detectors);

    % Singles masks per state — one mask per tomo channel = pair of detectors.
    nDet = size(D_ext, 2);
    singles_ch = [(1:2:nDet).', (2:2:nDet).'];
    nState = length(Q);
    singlesMask = cell(nState, 1);
    for j = 1:nState
        Qj = Q(j).OccupationList;
        L  = size(Qj, 1);
        sm = false(L, size(singles_ch, 1));
        for k = 1:size(singles_ch, 1)
            sm(:, k) = (Qj(:, singles_ch(k,1)) >= 1) | (Qj(:, singles_ch(k,2)) >= 1);
        end
        singlesMask{j} = sm;
    end

    pre = struct( ...
        'n',          n, ...
        'N',          N, ...
        'E',          E, ...
        'R_mod',      R_mod, ...
        'SigmaR',     SigmaR, ...
        'indexR',     indexR, ...
        'F',          F, ...
        'S_mod',      S_mod, ...
        'I_transv',   I_transv, ...
        'raw_cI',     raw_cI, ...
        'raw_bar_cI', raw_bar_cI, ...
        'tomoKeepIdx', keepIdx, ...
        'D_ext',      D_ext, ...
        'J',          {J}, ...
        'D_mod',      D_mod, ...
        'SigmaD',     SigmaD, ...
        'Q',          Q, ...
        'K',          {K}, ...
        'Q_mod',      Q_mod, ...
        'indexList',  indexList, ...
        'singlesMask',{singlesMask});
end

function p = addSinglesTot(p, singlesMask, D_mod) %#ok<INUSD>
% Compute p(1).SinglesTot from the cached singles masks and the
% ProbabilityOut already populated by OutputProbabilities.
    nState = numel(singlesMask);
    if nState == 0
        p(1).SinglesTot = [];
        return;
    end
    nPhase  = size(p(1).ProbabilityOut, 2);
    nTomoCh = size(singlesMask{1}, 2);
    p(1).SinglesTot = zeros(nTomoCh, nPhase);
    for j = 1:nState
        sm  = singlesMask{j};
        Pj  = p(j).ProbabilityOut;
        for k = 1:nTomoCh
            mk = sm(:, k);
            if any(mk)
                p(1).SinglesTot(k, :) = p(1).SinglesTot(k, :) + sum(Pj(mk, :), 1);
            end
        end
    end
end

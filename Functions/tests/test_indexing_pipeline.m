function test_indexing_pipeline()
% TEST_INDEXING_PIPELINE  End-to-end test for the tomography indexing rewrite.
%   Builds the same inputs CoincCollectiveInt_Tomos feeds to the
%   tomography stage, then runs the *legacy* trio
%       occupation_list_out_tomos_legacy
%       coincIndexing_legacy
%       OutputProbabilities_legacy
%   alongside the optimised trio
%       occupation_list_out_tomos
%       coincIndexing
%       OutputProbabilities
%   and compares the externally-visible probability totals
%   (FourFoldsTot, FourFoldsNTot, ThreeFoldsTot, ThreeFoldsNTot,
%    TwoFoldsTot, TwoFoldsNTot).
%
%   Tolerance: max|new - legacy| < 1e-10. Anything larger means the
%   rewrite is not numerically equivalent.

    % Walk up two directories from Functions/tests/ to reach the repo root,
    % then genpath registers Functions/ and Functions/legacy/ for the test.
    addpath(genpath(fileparts(fileparts(fileparts(mfilename('fullpath'))))));

    rng(0);

    cases = { ...
        struct('R',[1 1 1 1],'lossy',true,'name','R=[1 1 1 1] lossy'); ...
        struct('R',[2 1 1 2],'lossy',true,'name','R=[2 1 1 2] lossy (production)'); ...
        struct('R',[2 2 2 2],'lossy',true,'name','R=[2 2 2 2] lossy (N=8)'); ...
    };

    fprintf('\n');
    fprintf('==============================================================\n');
    fprintf('  occupation_list_out_tomos + coincIndexing + OutputProbabilities\n');
    fprintf('  end-to-end correctness + speed test\n');
    fprintf('==============================================================\n');

    all_pass = true;
    for c = 1:numel(cases)
        all_pass = run_case(cases{c}) && all_pass;
    end

    fprintf('\n');
    if all_pass
        fprintf('All cases passed.\n');
    else
        error('At least one case failed.');
    end
end

function ok = run_case(s)
    R = s.R; n = length(R); N = sum(R);

    % --- Build the "upstream" inputs (same structure as CoincCollectiveInt_Tomos)
    if s.lossy
        eta_in  = 0.5 + 0.4*rand(1,n);
        eta_out = 0.5 + 0.4*rand(1,n);
        nu_bs   = 0.4 + 0.2*rand(1,n/2);
        U       = unitary_losses(n, eta_in, eta_out, nu_bs);
        R_ext   = mode_occupation_losses(n, R);
    else
        U_bs    = [1 1; 1 -1]/sqrt(2);
        U       = kron(eye(n/2), U_bs);
        R_ext   = R;
    end

    nu_tomos = 0.4 + 0.2*rand(1, n);
    U_tomos  = unitary_tomos(n, nu_tomos);

    E         = assignment_list(R_ext, N);
    R_mod     = multinomialcoeff(N, R_ext);
    [SigmaR, indexR] = transversal(R_ext, N);
    S         = occupation_list_out(R_ext, n);
    F         = assignment_list(S, N);
    S_reduced = reduced_out_events(n, S);
    S_mod     = multinomialcoeff(N, S);

    [~, I_transv, raw_bar_cI, raw_cI] = int_state(R);
    if n == 2
        phase = 0;
    else
        phase = [0 zeros(1,(n-2)/2) 0];
    end
    c_I = phaseAddition(R, I_transv, raw_cI, raw_bar_cI, phase);
    i1 = [1;0]; i2 = [0;1];

    Omega = superposition(R, SigmaR, indexR, I_transv, c_I, i1, i2);
    rho_e = rho_coeff(SigmaR, Omega, R_mod);

    % Use the same single phase point used by ParametersEstimation's TEST block.
    nPhase   = 3;
    p_matrix_full = zeros(size(F,1), nPhase);
    for p = 1:nPhase
        % Reuse the single rho_e for all phase points — we only need
        % p_matrix to be non-trivial in shape, not phase-correct, since the
        % comparison between legacy and new only needs identical inputs.
        p_matrix_full(:, p) = prob_vec(indexR, S_mod, rho_e, U, E, F);
    end

    % --- Coincidence index sets (same as CoincCollectiveInt_Tomos)
    index_coinc       = find(sum(S_reduced >= 1, 2) == n);
    comb_threeFolds   = nchoosek((1:length(R)),3);
    comb_twoFolds     = nchoosek((1:length(R)),2);
    channels          = 1:length(R);
    index_threeFolds  = zeros(size(comb_threeFolds,1), 0);
    index_twoFolds    = {};
    for k = 1:size(comb_threeFolds,1)
        idx = find(and(S_reduced(:,comb_threeFolds(k,1))>=1, ...
                  and(S_reduced(:,comb_threeFolds(k,2))>=1, ...
                      S_reduced(:,comb_threeFolds(k,3))>=1)))';
        index_threeFolds(k, 1:length(idx)) = idx;
    end
    for k = 1:size(comb_twoFolds,1)
        idx = find(and(S_reduced(:,comb_twoFolds(k,1))>=1, ...
                       S_reduced(:,comb_twoFolds(k,2))>=1))';
        if ~isempty(idx)
            index_twoFolds{end+1,1} = idx; %#ok<AGROW>
        end
    end
    index_p_matrix = index_coinc;
    for k = 1:size(index_threeFolds,1)
        v = index_threeFolds(k,:); v = v(v~=0);
        index_p_matrix = vertcat(index_p_matrix, v(:)); %#ok<AGROW>
    end
    for k = 1:numel(index_twoFolds)
        index_p_matrix = vertcat(index_p_matrix, index_twoFolds{k}(:)); %#ok<AGROW>
    end
    index_p_matrix = unique(index_p_matrix);

    p_matrix = p_matrix_full(index_p_matrix, :);
    D        = S_reduced(index_p_matrix, :);

    % --- Tomography-stage inputs (input to occupation_list_out_tomos / coincIndexing / OutputProbabilities)
    D_ext  = mode_occupation_tomos(D);
    J      = assignment_list_tomos(D_ext);
    D_mod  = multinomialcoeff_tomos(D_ext);
    SigmaD = transversal_tomos(D_ext);

    % --- Run LEGACY trio
    t = tic;
    Q_legacy        = occupation_list_out_tomos_legacy(D_ext, n);
    K_legacy        = assignment_list_tomos(Q_legacy);
    Q_mod_legacy    = multinomialcoeff_tomos(Q_legacy);
    [combFour, combThree, combTwo] = channel_combination(D_ext, n);
    detectors       = 1:size(D_ext, 2);
    indexList_leg   = coincIndexing_legacy(Q_legacy, combFour, combThree, combTwo, detectors);
    pc_legacy       = OutputProbabilities_legacy(p_matrix, U_tomos, D_ext, n, D_mod, SigmaD, J, Q_mod_legacy, K_legacy, indexList_leg);
    t_legacy = toc(t);

    % --- Run NEW trio
    t = tic;
    Q_new        = occupation_list_out_tomos(D_ext, n);
    K_new        = assignment_list_tomos(Q_new);
    Q_mod_new    = multinomialcoeff_tomos(Q_new);
    indexList_new = coincIndexing(Q_new, combFour, combThree, combTwo, detectors);
    pc_new       = OutputProbabilities(p_matrix, U_tomos, D_ext, n, D_mod, SigmaD, J, Q_mod_new, K_new, indexList_new);
    t_new = toc(t);

    % --- Compare every externally-visible *Tot field
    fprintf('\n--- %s ---\n', s.name);
    fprintf('  |D_ext| = %d   nPhase = %d   total tomo pipeline:  legacy %7.3f s   new %7.3f s   speedup %5.1fx\n', ...
            size(D_ext,1), nPhase, t_legacy, t_new, t_legacy/max(t_new,eps));

    fields = {'FourFoldsTot','FourFoldsNTot','ThreeFoldsTot','ThreeFoldsNTot','TwoFoldsTot','TwoFoldsNTot'};
    ok = true;
    for f = fields
        a = pc_legacy(1).(f{1});
        b = pc_new(1).(f{1});
        % Both might be the scalar 0 if there were no events — coerce shapes
        if isequal(size(a), [1 1]) && a == 0 && all(b(:) == 0)
            err = 0;
        elseif isequal(size(b), [1 1]) && b == 0 && all(a(:) == 0)
            err = 0;
        else
            err = max(abs(a(:) - b(:)));
        end
        denom = max(abs(a(:)));
        if denom == 0; rel = 0; else; rel = err / denom; end
        pass = err < 1e-10;
        ok = ok && pass;
        fprintf('    %-15s   max |Delta| = %.3e   max rel = %.3e   %s\n', ...
                f{1}, err, rel, ifelse(pass, 'PASS', 'FAIL'));
    end

    if ok
        fprintf('  PASS\n');
    else
        fprintf('  FAIL\n');
    end
end

function out = ifelse(cond, a, b)
    if cond; out = a; else; out = b; end
end

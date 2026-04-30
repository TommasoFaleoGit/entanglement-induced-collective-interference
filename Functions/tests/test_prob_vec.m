function test_prob_vec()
% TEST_PROB_VEC  Verify prob_vec.m matches prob_vec_legacy.m and time both.
%   Builds the same inputs prob_vec sees inside CoincCollectiveInt_Tomos
%   for a few representative occupation lists, runs both implementations,
%   asserts pointwise agreement, and prints the speedup.
%
%   Tolerance: max|p_legacy - p_new| < 1e-10. Anything above that means
%   the optimised version is not numerically equivalent.

    % Walk up two directories from Functions/tests/ to reach the repo root,
    % then genpath registers Functions/ and Functions/legacy/ for the test.
    addpath(genpath(fileparts(fileparts(fileparts(mfilename('fullpath'))))));

    rng(0);

    cases = { ...
        struct('R',[1 1 1 1],'lossy',false,'name','R=[1 1 1 1] lossless'); ...
        struct('R',[1 1 1 1],'lossy',true ,'name','R=[1 1 1 1] lossy'   ); ...
        struct('R',[2 1 1 2],'lossy',false,'name','R=[2 1 1 2] lossless'); ...
        struct('R',[2 1 1 2],'lossy',true ,'name','R=[2 1 1 2] lossy (production)'); ...
    };

    fprintf('\n');
    fprintf('==============================================================\n');
    fprintf('  prob_vec correctness + speed test\n');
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

    E             = assignment_list(R_ext, N);
    R_mod         = multinomialcoeff(N, R_ext);
    [SigmaR, indexR] = transversal(R_ext, N);
    S             = occupation_list_out(R_ext, n);
    F             = assignment_list(S, N);
    S_mod         = multinomialcoeff(N, S);

    [~, I_transv, raw_bar_cI, raw_cI] = int_state(R);
    if n == 2
        phase = 0;
    else
        phase = [0 zeros(1,(n-2)/2) 0];   % psi_plus, phi_coll = 0
    end
    c_I = phaseAddition(R, I_transv, raw_cI, raw_bar_cI, phase);

    i1    = [1;0];
    i2    = [0;1];
    Omega = superposition(R, SigmaR, indexR, I_transv, c_I, i1, i2);
    rho_e = rho_coeff(SigmaR, Omega, R_mod);

    fprintf('\n--- %s ---\n', s.name);
    fprintf('  |F| = %d   |Sigma| = %d   N = %d   dim(U) = %d\n', ...
            size(F,1), size(indexR,1), N, size(U,1));

    % Time both. Run new first, in case BLAS warm-up matters.
    t = tic;  p_new    = prob_vec       (indexR, S_mod, rho_e, U, E, F);  t_new    = toc(t);
    t = tic;  p_legacy = prob_vec_legacy(indexR, S_mod, rho_e, U, E, F);  t_legacy = toc(t);

    abs_err = max(abs(p_legacy - p_new));
    rel_err = abs_err / max(abs(p_legacy));
    sumLegacy = sum(p_legacy);
    sumNew    = sum(p_new);

    fprintf('  legacy: %8.3f s    new: %8.3f s    speedup: %6.1fx\n', t_legacy, t_new, t_legacy/t_new);
    fprintf('  max |Delta p| = %.3e    max relative error = %.3e\n', abs_err, rel_err);
    fprintf('  sum(p_legacy) = %.10f    sum(p_new) = %.10f\n', sumLegacy, sumNew);

    ok = abs_err < 1e-10;
    if ok
        fprintf('  PASS\n');
    else
        fprintf('  FAIL  (tolerance 1e-10 exceeded)\n');
    end
end

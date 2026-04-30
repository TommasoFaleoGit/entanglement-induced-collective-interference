function test_rho_coeff()
% TEST_RHO_COEFF  Verify rho_coeff.m matches rho_coeff_legacy.m and time both.
%   Builds the same Omega tensor rho_coeff sees inside CoincCollectiveInt_Tomos
%   for a few representative occupation lists, runs both implementations,
%   asserts pointwise agreement, and prints the speedup.
%
%   Tolerance: max|rho_legacy - rho_new| < 1e-12.

    % Walk up two directories from Functions/tests/ to reach the repo root,
    % then genpath registers Functions/ and Functions/legacy/ for the test.
    addpath(genpath(fileparts(fileparts(fileparts(mfilename('fullpath'))))));

    cases = { ...
        struct('R',[1 1 1 1],'lossy',false,'name','R=[1 1 1 1] lossless'); ...
        struct('R',[2 1 1 2],'lossy',false,'name','R=[2 1 1 2] lossless'); ...
        struct('R',[2 1 1 2],'lossy',true ,'name','R=[2 1 1 2] lossy (production)'); ...
        struct('R',[2 2 2 2],'lossy',false,'name','R=[2 2 2 2] lossless (N=8)'); ...
    };

    fprintf('\n');
    fprintf('==============================================================\n');
    fprintf('  rho_coeff correctness + speed test\n');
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
        R_ext = mode_occupation_losses(n, R);
    else
        R_ext = R;
    end

    R_mod         = multinomialcoeff(N, R_ext);
    [SigmaR, indexR] = transversal(R_ext, N);

    [~, I_transv, raw_bar_cI, raw_cI] = int_state(R);
    if n == 2
        phase = 0;
    else
        phase = [0 zeros(1,(n-2)/2) 0];
    end
    c_I = phaseAddition(R, I_transv, raw_cI, raw_bar_cI, phase);

    i1 = [1;0];
    i2 = [0;1];
    Omega = superposition(R, SigmaR, indexR, I_transv, c_I, i1, i2);

    fprintf('\n--- %s ---\n', s.name);
    fprintf('  dim(Omega) = %d x %d   R_mod = %g\n', size(Omega,1), size(Omega,2), R_mod);

    % Time both. Run new first.
    t = tic;  rho_new    = rho_coeff       (SigmaR, Omega, R_mod);  t_new    = toc(t);
    t = tic;  rho_legacy = rho_coeff_legacy(SigmaR, Omega, R_mod);  t_legacy = toc(t);

    abs_err = max(abs(rho_legacy(:) - rho_new(:)));
    denom   = max(abs(rho_legacy(:)));
    if denom == 0
        rel_err = 0;
    else
        rel_err = abs_err / denom;
    end

    fprintf('  legacy: %8.3f s    new: %8.3f s    speedup: %8.1fx\n', t_legacy, t_new, t_legacy/t_new);
    fprintf('  max |Delta rho| = %.3e    max relative error = %.3e\n', abs_err, rel_err);

    ok = abs_err < 1e-12;
    if ok
        fprintf('  PASS\n');
    else
        fprintf('  FAIL  (tolerance 1e-12 exceeded)\n');
    end
end

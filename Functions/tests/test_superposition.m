function test_superposition()
% TEST_SUPERPOSITION  Verify superposition.m matches superposition_legacy.m and time both.
%   Builds the same inputs superposition sees inside CoincCollectiveInt_Tomos
%   for a few representative occupation lists, runs both implementations,
%   asserts pointwise agreement, and prints the speedup.
%
%   Tolerance: max|Omega_legacy - Omega_new| < 1e-12. Anything above that
%   means the optimised version is not numerically equivalent.

    % Walk up two directories from Functions/tests/ to reach the repo root,
    % then genpath registers Functions/ and Functions/legacy/ for the test.
    addpath(genpath(fileparts(fileparts(fileparts(mfilename('fullpath'))))));

    cases = { ...
        struct('R',[1 1 1 1],'lossy',false,'name','R=[1 1 1 1] lossless'); ...
        struct('R',[1 1 1 1],'lossy',true ,'name','R=[1 1 1 1] lossy'   ); ...
        struct('R',[2 1 1 2],'lossy',false,'name','R=[2 1 1 2] lossless'); ...
        struct('R',[2 1 1 2],'lossy',true ,'name','R=[2 1 1 2] lossy (production)'); ...
        struct('R',[2 2 2 2],'lossy',false,'name','R=[2 2 2 2] lossless (N=8)'); ...
    };

    fprintf('\n');
    fprintf('==============================================================\n');
    fprintf('  superposition correctness + speed test\n');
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

    [SigmaR, indexR] = transversal(R_ext, N);

    [~, I_transv, raw_bar_cI, raw_cI] = int_state(R);
    if n == 2
        phase = 0;
    else
        phase = [0 zeros(1,(n-2)/2) 0];   % psi_plus, phi_coll = 0
    end
    c_I = phaseAddition(R, I_transv, raw_cI, raw_bar_cI, phase);

    i1 = [1;0];
    i2 = [0;1];

    fprintf('\n--- %s ---\n', s.name);
    fprintf('  |Sigma| = %d   |I_transv| = %d   N = %d\n', ...
            size(SigmaR,1), size(I_transv,1), N);

    % Time both. Run new first in case anything cold-starts.
    t = tic;  Omega_new    = superposition       (R, SigmaR, indexR, I_transv, c_I, i1, i2);  t_new    = toc(t);
    t = tic;  Omega_legacy = superposition_legacy(R, SigmaR, indexR, I_transv, c_I, i1, i2);  t_legacy = toc(t);

    abs_err = max(abs(Omega_legacy(:) - Omega_new(:)));
    denom   = max(abs(Omega_legacy(:)));
    if denom == 0
        rel_err = 0;
    else
        rel_err = abs_err / denom;
    end

    fprintf('  legacy: %8.3f s    new: %8.3f s    speedup: %6.1fx\n', t_legacy, t_new, t_legacy/t_new);
    fprintf('  max |Delta Omega| = %.3e    max relative error = %.3e\n', abs_err, rel_err);

    ok = abs_err < 1e-12;
    if ok
        fprintf('  PASS\n');
    else
        fprintf('  FAIL  (tolerance 1e-12 exceeded)\n');
    end
end

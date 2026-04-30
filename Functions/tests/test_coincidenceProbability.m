function test_coincidenceProbability()
% TEST_COINCIDENCEPROBABILITY  Verify the optimised coincidenceProbability matches the legacy.
%   Builds the same call pattern ParametersEstimation makes (9 distinct R
%   values × multiple parameter combinations) and checks that
%       Functions/coincidenceProbability.m  (F1 + F2 rewrite)
%   produces the same FourFoldsTot, FourFoldsNTot, ThreeFoldsTot,
%   ThreeFoldsNTot, TwoFoldsTot, TwoFoldsNTot, SinglesTot as
%       Functions/coincidenceProbability_legacy.m.
%
%   Also reports speedups for two regimes:
%     (a) Cold call:  cache miss for each R (first ever call).
%     (b) Warm calls: cache hit for each R (typical optimiser iteration).
%
%   Tolerance: max|new - legacy| < 1e-10.

    % Walk up two directories from Functions/tests/ to reach the repo root,
    % then genpath registers Functions/ and Functions/legacy/ for the test.
    addpath(genpath(fileparts(fileparts(fileparts(mfilename('fullpath'))))));

    % Clear the persistent cache inside coincidenceProbability so the cold
    % timing is honest.
    clear coincidenceProbability;

    rng(0);

    % The 9 occupation lists used by ParametersEstimation.m.
    R_list = {[1 0 0 1], [0 1 1 0], [1 1 1 1], [2 0 0 2], [0 2 2 0], ...
              [2 1 1 2], [1 2 2 1], [3 0 0 3], [0 3 3 0]};
    nR = numel(R_list);

    % Match the call signature in ParametersEstimation.m's TEST block.
    entangledState = 'psi_plus';
    phi_min = pi/2;
    phi_max = pi/2;
    n_point = 1;
    nu_tomos = [0.5 0.5 0.5 0.5];

    % Two parameter sets — represents two optimiser iterations with the same R cache.
    paramsA.eta_in  = [0.410975 0.639389 0.4    0.8];
    paramsA.eta_out = [0.633553 0.638745 0.497303 0.631929];
    paramsA.nu_bs   = [0.51018  0.45];

    paramsB.eta_in  = paramsA.eta_in  + 0.01 * randn(1, 4);
    paramsB.eta_out = paramsA.eta_out + 0.01 * randn(1, 4);
    paramsB.nu_bs   = paramsA.nu_bs   + 0.01 * randn(1, 2);

    fprintf('\n');
    fprintf('==============================================================\n');
    fprintf('  coincidenceProbability correctness + speed test\n');
    fprintf('==============================================================\n');

    fields = {'FourFoldsTot','FourFoldsNTot','ThreeFoldsTot','ThreeFoldsNTot', ...
              'TwoFoldsTot','TwoFoldsNTot','SinglesTot'};

    all_pass = true;

    % ---------- Pass 1: each R seen for the first time (cache miss) ----------
    fprintf('\n--- Cold call (cache miss): paramsA ---\n');
    [pcL_A, tL_cold] = run_pipeline(@coincidenceProbability_legacy, R_list, paramsA, ...
                                    phi_min, phi_max, n_point, nu_tomos, entangledState);
    [pcN_A, tN_cold] = run_pipeline(@coincidenceProbability,        R_list, paramsA, ...
                                    phi_min, phi_max, n_point, nu_tomos, entangledState);
    fprintf('  legacy total: %7.3f s    new total: %7.3f s    speedup: %5.1fx\n', ...
            tL_cold, tN_cold, tL_cold / max(tN_cold, eps));
    all_pass = compare_pcs(R_list, pcL_A, pcN_A, fields) && all_pass;

    % ---------- Pass 2: paramsB — for the legacy this is recomputation;
    %                              for the new it is cache hit on R-precompute.
    fprintf('\n--- Warm call (cache hit): paramsB ---\n');
    [pcL_B, tL_warm] = run_pipeline(@coincidenceProbability_legacy, R_list, paramsB, ...
                                    phi_min, phi_max, n_point, nu_tomos, entangledState);
    [pcN_B, tN_warm] = run_pipeline(@coincidenceProbability,        R_list, paramsB, ...
                                    phi_min, phi_max, n_point, nu_tomos, entangledState);
    fprintf('  legacy total: %7.3f s    new total: %7.3f s    speedup: %5.1fx\n', ...
            tL_warm, tN_warm, tL_warm / max(tN_warm, eps));
    all_pass = compare_pcs(R_list, pcL_B, pcN_B, fields) && all_pass;

    % ---------- Pass 3: same paramsA again — both should be deterministic;
    %                    new still benefits from cache.
    fprintf('\n--- Repeat warm call (cache hit): paramsA again ---\n');
    [pcL_A2, tL_warm2] = run_pipeline(@coincidenceProbability_legacy, R_list, paramsA, ...
                                      phi_min, phi_max, n_point, nu_tomos, entangledState);
    [pcN_A2, tN_warm2] = run_pipeline(@coincidenceProbability,        R_list, paramsA, ...
                                      phi_min, phi_max, n_point, nu_tomos, entangledState);
    fprintf('  legacy total: %7.3f s    new total: %7.3f s    speedup: %5.1fx\n', ...
            tL_warm2, tN_warm2, tL_warm2 / max(tN_warm2, eps));
    all_pass = compare_pcs(R_list, pcL_A2, pcN_A2, fields) && all_pass;

    fprintf('\n');
    fprintf('Total wall-clock across the three passes:\n');
    fprintf('  legacy: %7.3f s    new: %7.3f s    overall speedup: %5.1fx\n', ...
            tL_cold + tL_warm + tL_warm2, tN_cold + tN_warm + tN_warm2, ...
            (tL_cold + tL_warm + tL_warm2) / max(tN_cold + tN_warm + tN_warm2, eps));

    fprintf('\n');
    if all_pass
        fprintf('All cases passed.\n');
    else
        error('At least one case failed.');
    end
end

function [pcs, t] = run_pipeline(probFn, R_list, params, phi_min, phi_max, n_point, nu_tomos, entangledState)
    pcs = cell(numel(R_list), 1);
    t = tic;
    for j = 1:numel(R_list)
        pcs{j} = probFn(R_list{j}, phi_min, phi_max, ...
                        params.eta_in, params.eta_out, params.nu_bs, ...
                        n_point, nu_tomos, entangledState);
    end
    t = toc(t);
end

function ok = compare_pcs(R_list, pcL, pcN, fields)
    ok = true;
    for j = 1:numel(R_list)
        for f = fields
            a = pcL{j}(1).(f{1});
            b = pcN{j}(1).(f{1});
            if isempty(a) && isempty(b)
                err = 0;
            elseif numel(a) == 1 && numel(b) > 0 && a == 0 && all(b(:) == 0)
                err = 0;
            elseif numel(b) == 1 && numel(a) > 0 && b == 0 && all(a(:) == 0)
                err = 0;
            else
                err = max(abs(a(:) - b(:)));
            end
            pass = err < 1e-10;
            ok = ok && pass;
            if ~pass
                fprintf('  R = [%s]   %-15s   max |Delta| = %.3e   FAIL\n', ...
                        num2str(R_list{j}), f{1}, err);
            end
        end
    end
    if ok
        fprintf('  All R values + all fields PASS\n');
    end
end

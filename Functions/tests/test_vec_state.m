function test_vec_state()
% TEST_VEC_STATE  Verify vec_state.m and vec_perm.m match the legacy versions.
%   Three layers of testing:
%     (1) Exhaustive vec_state on every label vector for c = 1..6.
%     (2) Random vec_perm over all (index, perm_index) pairs for several c.
%     (3) End-to-end via superposition for a few R values, asserting that
%         Omega is bit-for-bit identical when the underlying vec_state is
%         swapped (the only thing that changes here is the inner kernel).
%
%   Tolerance: max|new - legacy| < 1e-12 in all cases.

    % Walk up two directories from Functions/tests/ to reach the repo root,
    % then genpath registers Functions/ and Functions/legacy/ for the test.
    addpath(genpath(fileparts(fileparts(fileparts(mfilename('fullpath'))))));

    fprintf('\n');
    fprintf('==============================================================\n');
    fprintf('  vec_state / vec_perm correctness + speed test\n');
    fprintf('==============================================================\n');

    all_pass = true;
    all_pass = test_vec_state_exhaustive() && all_pass;
    all_pass = test_vec_perm_random()      && all_pass;
    all_pass = test_superposition_endtoend() && all_pass;

    fprintf('\n');
    if all_pass
        fprintf('All cases passed.\n');
    else
        error('At least one case failed.');
    end
end

function ok = test_vec_state_exhaustive()
    fprintf('\n--- vec_state: exhaustive over all label vectors ---\n');
    i1 = [1;0]; i2 = [0;1];

    ok = true;
    for c = 1:6
        % All 2^c label vectors with values in {1, 2}
        I = dec2bin(0:(2^c - 1), c) - '0' + 1;     % each row is a label vec

        t = tic; v_new    = vec_state       (I, i1, i2);  t_new    = toc(t);
        t = tic; v_legacy = vec_state_legacy(I, i1, i2);  t_legacy = toc(t);

        err = max(abs(v_legacy(:) - v_new(:)));

        % Sanity: each row of v_new is a one-hot vector
        sane = all(sum(v_new ~= 0, 2) == 1) && all(abs(sum(v_new, 2) - 1) < 1e-15);

        case_ok = (err < 1e-12) && sane;
        if t_new == 0; sp = Inf; else; sp = t_legacy / t_new; end

        fprintf('  c = %d   |I| = %4d   legacy: %7.4f s    new: %7.4f s   speedup: %6.1fx   max |Delta v| = %.1e   %s\n', ...
                c, size(I,1), t_legacy, t_new, sp, err, ifelse(case_ok, 'PASS', 'FAIL'));

        ok = ok && case_ok;
    end
end

function ok = test_vec_perm_random()
% Production calls vec_perm with a single row (one v2(kk,:) at a time),
% so we test that exact regime: nCalls independent single-row invocations.
    fprintf('\n--- vec_perm: random single-row inputs (production regime) ---\n');
    rng(0);
    i1 = [1;0]; i2 = [0;1];

    ok = true;
    for c = [3 5 7 8]
        nCalls = 5000;
        nPerm  = 50;
        index  = zeros(nPerm, c);
        for p = 1:nPerm
            index(p, :) = randperm(c);
        end

        I_rows      = randi(2, nCalls, c);
        perm_idx    = randi(nPerm, nCalls, 1);

        tot_new = 0;
        t = tic;
        for q = 1:nCalls
            v_new = vec_perm(index, I_rows(q, :), i1, i2, perm_idx(q));  %#ok<NASGU>
        end
        tot_new = toc(t);

        tot_legacy = 0;
        max_err    = 0;
        t = tic;
        for q = 1:nCalls
            v_legacy = vec_perm_legacy(index, I_rows(q, :), i1, i2, perm_idx(q));
            v_new    = vec_perm       (index, I_rows(q, :), i1, i2, perm_idx(q));
            max_err  = max(max_err, max(abs(v_legacy(:) - v_new(:))));
        end
        tot_legacy = toc(t) - tot_new;   % subtract the new-call overhead from the combined measurement

        case_ok = (max_err < 1e-12);
        if tot_new == 0; sp = Inf; else; sp = tot_legacy / tot_new; end

        fprintf('  c = %d   nCalls = %d   nPerm = %d   legacy: %7.4f s   new: %7.4f s   speedup: %6.1fx   max |Delta v| = %.1e   %s\n', ...
                c, nCalls, nPerm, tot_legacy, tot_new, sp, max_err, ifelse(case_ok, 'PASS', 'FAIL'));

        ok = ok && case_ok;
    end
end

function ok = test_superposition_endtoend()
    fprintf('\n--- superposition: end-to-end Omega via the new chain ---\n');
    i1 = [1;0]; i2 = [0;1];

    cases = { ...
        struct('R',[1 1 1 1],'lossy',false,'name','R=[1 1 1 1] lossless'); ...
        struct('R',[2 1 1 2],'lossy',false,'name','R=[2 1 1 2] lossless'); ...
        struct('R',[2 1 1 2],'lossy',true ,'name','R=[2 1 1 2] lossy'); ...
        struct('R',[2 2 2 2],'lossy',false,'name','R=[2 2 2 2] lossless N=8'); ...
    };

    ok = true;
    for c = 1:numel(cases)
        s = cases{c};
        R = s.R; n = length(R); N = sum(R);
        if s.lossy; R_ext = mode_occupation_losses(n, R); else; R_ext = R; end

        [SigmaR, indexR] = transversal(R_ext, N);
        [~, I_transv, raw_bar_cI, raw_cI] = int_state(R);
        if n == 2
            phase = 0;
        else
            phase = [0 zeros(1,(n-2)/2) 0];
        end
        c_I = phaseAddition(R, I_transv, raw_cI, raw_bar_cI, phase);

        % We compare the optimised superposition (which now uses the new
        % vec_state/vec_perm) against superposition_legacy (which uses
        % vec_state_legacy/vec_perm_legacy via its own internal calls).
        % superposition_legacy still calls the *current* vec_perm/vec_state
        % at runtime, however, so to get a true legacy-vs-new comparison
        % we temporarily build Omega via direct vec_perm_legacy calls.
        rSigma  = size(SigmaR, 1);
        rTransv = size(I_transv, 1);
        p       = size(I_transv, 2);

        % Build Omega using legacy chain explicitly (mirrors superposition.m
        % math; uses vec_perm_legacy -> vec_state_legacy).
        Omega_legacy = zeros(rSigma, 2^p);
        if n == 2
            indexBlocks = [1 1+R(1)];
        else
            indexBlocks = [1 2:2:(n-1) n];
        end
        v2_per_I = cell(rTransv, 1);
        for I = 1:rTransv
            v2_per_I{I} = build_v2(R, I_transv, I, indexBlocks, n);
        end
        for nu = 1:rSigma
            for I = 1:rTransv
                v2 = v2_per_I{I};
                for kk = 1:size(v2, 1)
                    Omega_legacy(nu, :) = Omega_legacy(nu, :) + ...
                        c_I(I) * vec_perm_legacy(indexR, v2(kk, :), i1, i2, nu);
                end
            end
        end

        % Build Omega via the optimised superposition (uses new vec_state/vec_perm).
        Omega_new = superposition(R, SigmaR, indexR, I_transv, c_I, i1, i2);

        err = max(abs(Omega_legacy(:) - Omega_new(:)));
        case_ok = err < 1e-12;
        fprintf('  %-32s   |Omega| = %d x %d   max |Delta Omega| = %.3e   %s\n', ...
                s.name, size(Omega_legacy,1), size(Omega_legacy,2), err, ifelse(case_ok, 'PASS', 'FAIL'));
        ok = ok && case_ok;
    end
end

function v2 = build_v2(R, I_transv, I, indexBlocks, n)
% Helper: the v2(I) construction lifted from superposition.m, used so that
% the end-to-end test can call vec_perm_legacy with the same v2 the new
% superposition would feed into vec_perm.
    if n == 2
        v2 = []; %#ok<NASGU>
        for kk = indexBlocks
            v1 = unique(npermutek(I_transv(I, kk:kk+R(kk==indexBlocks)-1), R(kk==indexBlocks)), 'rows');
            if kk == 1
                v2 = v1;
            else
                v2 = combvec(v1', v2');
            end
        end
        v2 = flip(v2', 2);
    else
        v2 = 0;
        for kk = indexBlocks
            if and(kk == 1, R(kk) > 0)
                v2 = unique(npermutek(I_transv(I, 1:R(kk)), R(kk)), 'rows');
            elseif and(kk == indexBlocks(end), R(kk) > 0)
                v1 = unique(npermutek(I_transv(I, sum(R(1:kk-1))+1:sum(R(1:kk))), R(kk)), 'rows');
                v2 = combvec(v2', v1')';
            elseif and(and(1 < kk, kk < indexBlocks(end)), R(kk) > 0)
                for kkk = [kk, kk+1]
                    v1 = unique(npermutek(I_transv(I, sum(R(1:kkk-1))+1:sum(R(1:kkk))), R(kkk)), 'rows');
                    if v2 == 0
                        v2 = v1;
                    else
                        v2 = combvec(v2', v1')';
                    end
                end
            end
        end
    end
end

function out = ifelse(cond, a, b)
    if cond; out = a; else; out = b; end
end

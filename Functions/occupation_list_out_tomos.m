function S = occupation_list_out_tomos(R, n)
% OCCUPATION_LIST_OUT_TOMOS  Output occupation lists for the tomography stage.
%   n        : number of modes for the unextended unitary
%   R        : input occupation list (R or R_ext if losses are considered)
%
%   Mathematically equivalent to occupation_list_out_tomos_legacy.m, but
%   replaces the inner combinator(int8(M+1), n_ratio) calls with a cached
%   ndgrid-based cartesian-product enumeration. combinator was being called
%   ~6000 times per occupation list at N=8, but only depends on (M, n_ratio)
%   — so we memoise it and reuse across rows of R.

    S = struct('OccupationList', []);

    n_ext = size(R, 2);
    n_ratio = n_ext / n;
    R_pair = zeros(1, n_ext / 2);

    index = 1:2:size(R, 2);
    nRows = size(R, 1);

    % Cache for cartesian-product enumeration keyed by max value M = R_pair(r).
    % cart_cache{M+1} holds rows of all (n_ratio)-tuples with values 0..M.
    cart_cache = cell(0, 1);

    for k = 1:nRows
        for r = index
            R_pair(index == r) = R(k, r) + R(k, r+1);
        end

        S_supp = [];
        for r = 1:length(R_pair)
            M = R_pair(r);
            s_comb = get_cart(M, n_ratio);

            % Keep only tuples whose entries sum to M (mirrors legacy's
            % `s_logic = sum(s_comb,2) == max(R_pair(r))` filter).
            S_support = s_comb(sum(s_comb, 2) == M, :);

            if r == 1
                S_supp = S_support;
            else
                S_supp = combvec(S_support', S_supp')';
            end
        end
        S(k).OccupationList = flip(S_supp, 2);
    end

    function s = get_cart(M, k)
        % Cartesian product of {0:M} ^ k, returned as (M+1)^k by k matrix.
        % Memoised across calls within this invocation of the parent.
        slot = M + 1;
        if slot <= numel(cart_cache) && ~isempty(cart_cache{slot})
            s = cart_cache{slot};
            return;
        end
        if k == 2
            [a, b] = ndgrid(0:M, 0:M);
            s = [a(:), b(:)];
        else
            % General k via recursion on ndgrid; in practice the existing
            % calls all use k = n_ratio = 2, but keep this for safety.
            grids = cell(1, k);
            [grids{:}] = ndgrid(0:M);
            s = zeros((M+1)^k, k);
            for kk = 1:k
                s(:, kk) = grids{kk}(:);
            end
        end
        % combinator's column ordering is reverse-major-first, so to match
        % the legacy result row-for-row we sort by the columns.
        s = sortrows(s);

        if slot > numel(cart_cache)
            cart_cache{slot, 1} = [];
        end
        cart_cache{slot} = s;
    end
end

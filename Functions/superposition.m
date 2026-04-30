function Omega = superposition(R,SigmaR,indexR,I_transv,c_I,i1,i2)
% SUPERPOSITION  Internal-state superposition vector for each external orbit rep.
%   Builds Omega(nu, :) = sum_I c_I(I) * sum_kk vec_perm(indexR, v2(I,kk,:), i1, i2, nu),
%   where v2(I, :, :) enumerates the permuted internal labellings for
%   internal transversal element I.
%
%   Mathematically identical to superposition_legacy.m, but precomputes
%   v2(I) once per internal transversal element instead of once per
%   (nu, I) pair. The npermutek/unique/combvec calls that build v2 depend
%   only on (R, I_transv(I, :)), so hoisting them out of the nu loop
%   removes O(rSigma) redundant evaluations.

    p       = size(I_transv,2);
    n       = length(R);
    rSigma  = size(SigmaR,1);
    rTransv = size(I_transv,1);

    Omega = zeros(rSigma, 2^p);

    % --- Precompute v2 per internal transversal element (phase-, nu-independent)
    v2_per_I = cell(rTransv, 1);

    if n == 2
        index = [1 1+R(1)];
        for I = 1:rTransv
            v2 = []; indexv2 = []; %#ok<NASGU>
            for kk = index
                [v1, indexv1] = unique( ...
                    npermutek(I_transv(I, kk:kk+R(kk==index)-1), R(kk==index)), 'rows');
                if kk == 1
                    v2      = v1;
                    indexv2 = indexv1; %#ok<NASGU>
                else
                    v2      = combvec(v1',     v2');
                    indexv2 = combvec(indexv1', indexv2'); %#ok<NASGU>
                end
            end
            v2_per_I{I} = flip(v2', 2);
        end
    else
        index = [1 2:2:(n-1) n];
        for I = 1:rTransv
            v2 = 0;
            for kk = index
                if and(kk == 1, R(kk) > 0)
                    v2 = unique(npermutek(I_transv(I, 1:R(kk)), R(kk)), 'rows');
                elseif and(kk == index(end), R(kk) > 0)
                    v1 = unique(npermutek(I_transv(I, sum(R(1:kk-1))+1:sum(R(1:kk))), R(kk)), 'rows');
                    v2 = combvec(v2', v1')';
                elseif and(and(1 < kk, kk < index(end)), R(kk) > 0)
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
            v2_per_I{I} = v2;
        end
    end

    % --- Accumulate Omega using the cached v2(I) for each external orbit rep
    for nu = 1:rSigma
        for I = 1:rTransv
            v2 = v2_per_I{I};
            for kk = 1:size(v2, 1)
                Omega(nu, :) = Omega(nu, :) + c_I(I) * vec_perm(indexR, v2(kk, :), i1, i2, nu);
            end
        end
    end
end

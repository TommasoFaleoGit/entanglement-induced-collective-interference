function p = prob_vec_legacy(indexR,S_mod,rho_e,U,E,F)
% PROB_VEC_LEGACY  Reference (slow) implementation of prob_vec.
%   Kept for numerical comparison against the optimised prob_vec. See
%   Functions/test_prob_vec.m. The two implementations must agree to
%   ~machine precision on every R; otherwise something is wrong with the
%   optimised version.

    p = zeros(size(F,1),1);

    for n = 1:length(p)
        prod = 1;
        for k = 1:size(indexR,1)
            Emu = perm(indexR,E,k);
            for kk = 1:size(indexR,1)
                Enu = perm(indexR,E,kk);
                for kkk = 1:size(indexR,2)
                    prod = prod*U(F(n,kkk),Emu(kkk))*conj(U(F(n,kkk),Enu(kkk)));
                end
                p(n) = p(n) + real(rho_e(k,kk)*prod);
                prod = 1;
            end
        end
        p(n) = S_mod(n)*p(n);
    end
end

function I_out = vec_perm_legacy(index,I,i1,i2,perm_index)
% VEC_PERM_LEGACY  Reference (slow) implementation of vec_perm.
%   Kept for numerical comparison against the optimised vec_perm. See
%   Functions/test_vec_state.m. The two implementations must agree to
%   ~machine precision.

    r = size(I,1);
    c = size(I,2);
    I_index = zeros(1,r);

    for k = 1:r
        for kk = 1:c
            I_index(k,kk) = I(k,index(perm_index,kk));
        end
    end
    I_out = vec_state_legacy(I_index,i1,i2);
end

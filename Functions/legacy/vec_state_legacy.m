function v = vec_state_legacy(I,i1,i2)
% VEC_STATE_LEGACY  Reference (slow) implementation of vec_state.
%   Kept for numerical comparison against the optimised vec_state. See
%   Functions/test_vec_state.m. The two implementations must agree to
%   ~machine precision.

    r = size(I,1);
    c = size(I,2);
    v = zeros(r,2^c)';

    for row = 1:r
        for col = c:-1:1
            if col==c
                if I(row,col)==1
                    v(1:length(i1),row) = i1;
                else
                    v(1:length(i2),row) = i2;
                end
            else
                if I(row,col)==1
                    v(1:(2^(c-col+1)),row) = kron(i1,v(1:(2^(c-col)),row));
                else
                    v(1:(2^(c-col+1)),row) = kron(i2,v(1:(2^(c-col)),row));
                end
            end
        end
    end
    v = v';
end

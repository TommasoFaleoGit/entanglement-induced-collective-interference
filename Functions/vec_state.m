function v = vec_state(I, i1, i2) %#ok<INUSD>
% VEC_STATE  Map label vectors to one-hot basis vectors of the 2^c-dim space.
%   v(row, :) = i_{I(row,1)} ⊗ i_{I(row,2)} ⊗ ... ⊗ i_{I(row,c)}
%   with i_1 = [1;0], i_2 = [0;1].
%
%   Mathematically identical to vec_state_legacy.m, but bypasses the
%   Kronecker-product chain. Each row of I encodes a position in the
%   2^c-dim basis as
%       idx(row) = 1 + sum_k (I(row,k) - 1) * 2^(c-k),
%   so v is a sparse one-hot matrix; we just place the 1s directly.
%   The i1, i2 arguments are retained for backward compatibility but are
%   no longer used.

    [r, c]  = size(I);
    weights = 2.^(c-1:-1:0).';                % c x 1
    idx     = 1 + (I - 1) * weights;          % r x 1, value in [1, 2^c]
    v       = zeros(r, 2^c);
    v(sub2ind(size(v), (1:r).', idx)) = 1;
end

function I_out = vec_perm(index, I, i1, i2, perm_index)
% VEC_PERM  Permute the columns of I by row perm_index of index, then map to a basis vector.
%
%   Mathematically identical to vec_perm_legacy.m, but the column
%   permutation is a single MATLAB indexing operation instead of a
%   nested for loop, and vec_state has been rewritten as direct one-hot
%   placement (see Functions/vec_state.m).

    I_index = I(:, index(perm_index, :));
    I_out   = vec_state(I_index, i1, i2);
end

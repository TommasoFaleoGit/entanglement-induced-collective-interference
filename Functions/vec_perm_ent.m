function I_out = vec_perm_ent(R,index,I,i1,i2,perm_index)
% Not optimized since now it takes only 1D arrays

    r = size(I,1);
    c = size(I,2);
    I_index = zeros(1,r);

    parfor k = 1:r
        for kk = 1:c
            I_index(k,kk) = I(k,index(perm_index,kk));
        end
    end
    I_out = vec_state_ent(R,I_index,i1,i2);
end
function Omega = int_vec_state_ent(R,Sigma,index,I,I_vec,cI,i1,i2)

    c = size(I,1);
    r = size(Sigma,1);
    Omega = zeros(r,size(I_vec,2));

    parfor row = 1:r
        for col = 1:c
            Omega(row,:) = Omega(row,:) + cI(col)*vec_perm_ent(R,index,I(col,:),i1,i2,row);
        end
    end
end
function V = perm(index,I,perm_index)

    r = size(I,1);
    c = size(I,2);
    V = zeros(r,c);
%     V_index = zeros(1,r);
    for k = 1:r
        for kk = 1:c
            V(k,kk) = I(k,index(perm_index,kk));
        end
    end
%     for k = 1:length(I)
%         V(k) = I(Sigma(perm_index,k));
%     end
end
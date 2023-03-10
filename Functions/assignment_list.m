function F = assignment_list(S,N)
    
    if sum(S,2)~=N
        error('The mode occupation list does not contain N particles')
    end

    r = size(S,1);
    c = size(S,2);

    F = zeros(r,N);
    kk = 1;

    for row = 1:r
        for k=1:c
            if S(row,k)==1
                F(row,kk) = k;
                kk = kk + 1;
            elseif S(row,k)>1 
                K = S(row,k);
                F(row,kk:kk+K-1) = k;
                kk = kk+K;
            end
        end
        kk = 1;
    end

end
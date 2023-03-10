function E = E_vec(v,N)

    l = length(v);
    E = zeros(N,1)';
    kk = 1;

    for k=1:l
        if v(k)==1
            E(kk) = k;
            kk = kk + 1;
        elseif v(k)>1 
            K = v(k);
            E(kk:kk+K-1) = k;
            kk = kk+K;
        end
    end

end
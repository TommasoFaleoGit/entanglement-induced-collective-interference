function D_ext = mode_occupation_tomos(D)
    
    D_ext = zeros(size(D,1),2*size(D,2));
    K = 1;
    
    for k = 1:size(D,1)
        for kk = 1:size(D,2)
            if kk==1
                D_ext(k,1) = D(k,1);
                K = 1;
            else
                K = K+2; 
                D_ext(k,K) = D(k,kk);
            end
        end
    end
end
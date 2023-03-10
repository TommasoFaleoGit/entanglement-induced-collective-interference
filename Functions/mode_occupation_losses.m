function R_ext = mode_occupation_losses(n,R)
    
    R_ext = zeros(1,3*n);
    K = 1;
    
    for k = 1:2:n
        if k==1
            R_ext(1:2) = R(1:2);
            K = 1;
        else
            K = K+6; 
            R_ext(K:K+1) = R(k:k+1);
        end
    end

end
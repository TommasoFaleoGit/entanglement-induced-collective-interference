function U = unitary_tomos(n,nu)
    
    syms eta
    U_bs = [sqrt(eta) sqrt(1-eta);
            sqrt(1-eta) -sqrt(eta)];
    
    U = zeros(2*n);
    K = 1;
    
    for k = 1:n
        if k==1
            U(1:2,1:2) = double(subs(U_bs,eta,nu(k)));
            K = 1;
        else
            K = K+2;
            U(K:K+1,K:K+1) = double(subs(U_bs,eta,nu(k)));
        end
        
    end
end
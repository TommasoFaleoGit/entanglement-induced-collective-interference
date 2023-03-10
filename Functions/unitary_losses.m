function U = unitary_losses(n,eta_in,eta_out,eta_bs)
    
    syms nu
    U_bs = [sqrt(nu) sqrt(1-nu);
            sqrt(1-nu) -sqrt(nu)];

    if or(length(eta_in)~=n,length(eta_out)~=n)
        error(['The number of efficiencies is not ', num2str(n)]);
    end

    U = zeros(3*n);
    K = 1;
    J = 1;

    for k = 1:2:n
        U_in = eye(6);
        U_out = eye(6);
        U_central = eye(6);

        U_in(1,1) = sqrt(eta_in(k));
        U_in(3,3) = sqrt(eta_in(k));
        U_in(1,3) = sqrt(1-eta_in(k));
        U_in(3,1) = sqrt(1-eta_in(k));
        U_in(2,2) = sqrt(eta_in(k+1));
        U_in(4,4) = sqrt(eta_in(k+1));
        U_in(2,4) = sqrt(1-eta_in(k+1));
        U_in(4,2) = sqrt(1-eta_in(k+1));

        U_out(1,1) = sqrt(eta_out(k));
        U_out(5,5) = sqrt(eta_out(k));
        U_out(1,5) = sqrt(1-eta_out(k));
        U_out(5,1) = sqrt(1-eta_out(k));
        U_out(2,2) = sqrt(eta_out(k+1));
        U_out(6,6) = sqrt(eta_out(k+1));
        U_out(2,6) = sqrt(1-eta_out(k+1));
        U_out(6,2) = sqrt(1-eta_out(k+1));

        U_central(1:2,1:2) = double(subs(U_bs,nu,eta_bs(J)));
        J = J + 1;
        
        if k==1
            U(1:6,1:6) = U_out*U_central*U_in;
            K = 1;
        else
            K = K+6;
            U(K:K+5,K:K+5) = U_out*U_central*U_in;
        end
        
    end
end
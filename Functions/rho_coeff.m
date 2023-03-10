function rho = rho_coeff(Sigma,Omega,R_mod)

    dim = size(Sigma,1);
    rho_upper = zeros(dim);
    rho_diag = zeros(dim);
    
    for k = 1:dim
        rho_diag(k,k) = dot(Omega(k,:),Omega(k,:));
        for kk = k+1:dim
            rho_upper(k,kk) = dot(Omega(kk,:),Omega(k,:));
        end
    end
    rho = (rho_upper+rho_upper'+rho_diag)/R_mod;
    %rho = (rho_upper+rho_upper'-eye(size(Sigma,1)).*diag(rho_upper))/R_mod;
end
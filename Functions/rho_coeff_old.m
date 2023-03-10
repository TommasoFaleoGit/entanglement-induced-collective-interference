function rho = rho_coeff_old(Sigma,Omega,R_mod)

    dim = size(Sigma,1);
    rho = zeros(dim);
    
    parfor k = 1:dim
        for kk = 1:dim
            rho(k,kk) = dot(Omega(kk,:),Omega(k,:));
        end
    end
    rho = rho/R_mod;
end
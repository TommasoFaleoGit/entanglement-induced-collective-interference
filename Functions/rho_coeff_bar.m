function rho = rho_coeff_bar(Sigma,Omega,R_mod)

    dim = size(Sigma,1);
    rho = zeros(dim);
    WaitMessage = parfor_wait(dim, 'Waitbar', true);

    parfor k = 1:dim
        for kk = 1:dim
            rho(k,kk) = dot(Omega(kk,:),Omega(k,:));
        end
        WaitMessage.Send;
        pause(0.0001);
    end
    WaitMessage.Destroy
    rho = rho/R_mod;
end
function rho = rho_coeff_legacy(Sigma,Omega,R_mod)
% RHO_COEFF_LEGACY  Reference (slow) implementation of rho_coeff.
%   Kept for numerical comparison against the optimised rho_coeff. See
%   Functions/test_rho_coeff.m. The two implementations must agree to
%   ~machine precision; otherwise something is wrong with the optimised
%   version.

    dim = size(Sigma,1);
    rho_upper = zeros(dim);
    rho_diag  = zeros(dim);

    for k = 1:dim
        rho_diag(k,k) = dot(Omega(k,:),Omega(k,:));
        for kk = k+1:dim
            rho_upper(k,kk) = dot(Omega(kk,:),Omega(k,:));
        end
    end
    rho = (rho_upper+rho_upper'+rho_diag)/R_mod;
end

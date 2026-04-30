function rho = rho_coeff(Sigma,Omega,R_mod) %#ok<INUSL>
% RHO_COEFF  Reduced external density matrix obtained by tracing out the internal state.
%   rho(k,kk) = <Omega(kk,:) | Omega(k,:)> / R_mod
%             = (Omega * Omega') / R_mod
%
%   Mathematically identical to rho_coeff_legacy.m, but evaluates the
%   dim*(dim+1)/2 inner products as a single Hermitian matrix multiply.
%   The Sigma argument is retained for backward compatibility but is no
%   longer used: dim is read from Omega.

    rho = (Omega * Omega') / R_mod;
end

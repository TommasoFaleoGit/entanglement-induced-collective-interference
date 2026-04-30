function p = prob_vec(indexR,S_mod,rho_e,U,E,F)
% PROB_VEC  Output detection probabilities, vectorised.
%   p(F) = S_mod(F) * Re[ A(F,:) * rho_e * A(F,:)' ],
%   with A(F,mu) = prod_k U(F_k, E^mu_k).
%
%   Mathematically identical to the legacy implementation in
%   prob_vec_legacy.m, but evaluates the (mu, nu) double sum as a single
%   BLAS-backed matrix product instead of an interpreted triple loop, and
%   precomputes each permuted assignment list once instead of |F| times.

    nSigma = size(indexR,1);
    N      = size(indexR,2);
    nF     = size(F,1);
    dimU   = size(U,1);

    % --- Precompute the permuted assignment list for every orbit rep
    Eperm = zeros(nSigma, N);
    for k = 1:nSigma
        Eperm(k,:) = perm(indexR, E, k);
    end

    % --- Build A(F, mu) = prod_k U(F_k, Eperm(mu, k))
    %     Each iteration of k below multiplies in one factor of the product;
    %     U(idx) is a vectorised gather using linear indexing.
    A = ones(nF, nSigma);
    for k = 1:N
        rowIdx = F(:, k);                            % nF x 1
        colIdx = Eperm(:, k).';                      % 1  x nSigma
        idx    = rowIdx + (colIdx - 1) * dimU;       % nF x nSigma  (linear into U)
        A      = A .* U(idx);
    end

    % --- Rowwise quadratic form: p(F) = S_mod(F) * real( A(F,:) * rho_e * A(F,:)' )
    p = S_mod(:) .* real( sum( (A * rho_e) .* conj(A), 2 ) );
end

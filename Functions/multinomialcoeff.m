function C = multinomialcoeff(N,R)
    
    r = size(R,1);
    C = ones(r,1);

    R = double(R);

    for row = 1:r
        den = prod(factorial(R(row,:)));
        C(row) = factorial(N)/den;
    end

end
 
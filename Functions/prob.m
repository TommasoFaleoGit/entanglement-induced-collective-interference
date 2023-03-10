function p = prob(R_mod,S_mod,coeff,U,indexR,E,F)
    %syms sum_vec p
    
    N = size(F,2);
    r = size(F,1);
    nR = size(indexR,3);
    p = zeros(size(F,1),1);
    sum_vec = zeros(r,1);
    
    parfor s = 1:r
        prod = 1;
        for k = 1:nR
            for kk = 1:size(indexR(:,:,k),1)
                if sum(indexR(kk,:,k))>0
                    Emu = perm(indexR(:,:,k),E(k,:),kk);
                    for n = 1:N
                        prod = prod*U(F(s,n),Emu(n));
                    end
                    sum_vec(s) = sum_vec(s) + coeff(k)*sqrt(S_mod(s)/R_mod(k))*prod;
                end
                prod = 1;
            end
        end
        p(s) = abs(sum_vec(s))^2;
    end
end
function p = prob_vec(indexR,S_mod,rho_e,U,E,F)

    %prod_vec = zeros(1,size(indexR,2));
    p = zeros(size(F,1),1);

    parfor n = 1:length(p)
        prod = 1;
        for k = 1:size(indexR,1)
            Emu = perm(indexR,E,k);
            for kk = 1:size(indexR,1)
                Enu = perm(indexR,E,kk);
                for kkk = 1:size(indexR,2)
                    prod = prod*U(F(n,kkk),Emu(kkk))*conj(U(F(n,kkk),Enu(kkk)));
                    %prod_vec(kkk) = U(F(n,kkk),Emu(kkk))*conj(U(F(n,kkk),Enu(kkk)));
                end
                p(n) = p(n) + real(rho_e(k,kk)*prod);
                prod = 1;
            end
        end
        p(n) = S_mod(n)*p(n);
    end
end
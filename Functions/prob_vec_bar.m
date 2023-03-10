function p = prob_vec_bar(indexR,S_mod,rho_e,U,E,F)

    prod = 1;
    p = zeros(size(F,1),1);
    h = waitbar(0,'Please wait..','Name','Pump envelope function calculation');
    hh = 0;
    TEi = clock;

    for n = 1:length(p)
        for k = 1:size(indexR,1)
            Emu = perm(indexR,E,k);
            for kk = 1:size(indexR,1)
                Enu = perm(indexR,E,kk);
                for kkk = 1:size(indexR,2)
                    prod = prod*U(F(n,kkk),Emu(kkk))*conj(U(F(n,kkk),Enu(kkk)));
                    %prod = U(F(n,kkk),Emu(kkk))*conj(U(F(n,kkk),Enu(kkk)));
                end
                p(n) = p(n) + rho_e(k,kk)*prod;
                prod = 1;
            end
            hh = hh + 1;
            h = RefreshWaitBar(h,hh,TEi,1:length(p),1:size(indexR,1));
        end
        p(n) = S_mod(n)*p(n);
    end
    close(h)
end
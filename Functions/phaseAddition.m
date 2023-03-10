function [cI,bar_cI] = phaseAddition(R,I_transv,cI,bar_cI,phase)

    n = length(R);

    if n==2
        for k=1:size(I_transv,1)
            for kk=1:R(1)
                if I_transv(k,kk) == 2
                    bar_cI(k) = bar_cI(k)*exp(1i*phase);
                    cI(k) = cI(k)*exp(1i*phase);
                end
            end
        end
    else
        index = [1 2:2:(n-1) n];
        parfor k = 1:size(I_transv,1)
            for m=index
                if R(m)~=0
                    if or(m==1,m==n)
                        for kk=1:R(m)
                            if I_transv(k,kk+sum(R(index(index<m)))) == 2
                                bar_cI(k) = bar_cI(k)*exp(1i*phase(m==index));
                                cI(k) = cI(k)*exp(1i*phase(m==index));
                            end
                        end                  
                    else
                        for kk=1:R(m)%1:2:2*R(m) before
                            if I_transv(k,kk+sum(R(index(index<m)))) == 2
                                bar_cI(k) = bar_cI(k)*exp(1i*phase(m==index));
                                cI(k) = cI(k)*exp(1i*phase(m==index));
                            end
                        end
                    end
                end
            end
        end
    end

end
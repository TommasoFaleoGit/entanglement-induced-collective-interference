function [R_ext,E_ext] = pol_mode(R,I_transv)

    n = length(R);
    N = sum(R);
    r = size(I_transv,1);

    R_ext = zeros(r,2*n);
    E_ext = zeros(r,N);
    
    for k = 1:r
        for kk = 1:n
            for kkk = 1:R(kk)
                if I_transv(k,sum(R(1:kk))-R(kk)+kkk)==1
                    R_ext(k,2*kk-1) = R_ext(k,2*kk-1) + 1;
                else
                    R_ext(k,2*kk) = R_ext(k,2*kk) + 1;
                end
            end            
        end
        E_ext(k,:) = assignment_list(R_ext(k,:),N);
    end

end
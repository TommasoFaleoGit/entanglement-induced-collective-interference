function [c,I_out] = coeff_assign_list(R,I,phase)
    
    dim = size(I,1);
    N = size(I,2);
    n = length(R);

    if n == 2
        P_index = 1;
    elseif R(1)~=0
        P_index = [1 2:2:n];
    else
        P_index = 2:2:n-1;
    end
    
    P = R(P_index);

    if length(phase)~=length(P_index)
        error(['The number of phases is not ', num2str(length(P_index))])
    end

    norm_factor = 2^(-sum(P)/2);
    
    if N==2
        c = (2^(-(1/2)))*ones(dim,1)';
    else
        c = (ones(dim,1)*norm_factor)';
    end
    
    if n==2
        for k=1:dim
            for kk=1:R(1)
                if I(k,kk) == 2
                    c(k) = c(k)*exp(1i*phase);
                end
            end
        end
        % renormalization: coeff. cI from \bar{c}I
        SR = prod(factorial(R));
        for k = 1:dim
            num = 1;
            r_tot = 1;
            for r = R
                if r~=0
                    v = I(k,r_tot:r_tot+r-1);
                    [~,~,ix] = unique(v);
                    num = num*prod(factorial(accumarray(ix,1).'));
                    v1 = unique(npermutek(I(k,r_tot:r_tot+r-1),r),'rows');
                    if r_tot==1
                        v_support = v1;
                    else
                        v_support = combvec(v1',v_support');
                    end
                end
                r_tot = r_tot + r;
            end
            v_support = flip(v_support',2);
            I_out(1:size(v_support,1),1:size(v_support,2),k) = v_support;
            c(k)=c(k)*sqrt(num/SR);
        end
        return
    end

    index = 1;

    for k = 1:dim
        if I(k,1) == 2
            c(k) = c(k)*exp(1i*phase(index));
        end
        index = index + 1;
        for kk = 2:2:N
            if I(k,kk) == 2
                c(k) = c(k)*exp(1i*phase(index));
                index = index + 1;
            end
        end
        index = 1;
    end
end
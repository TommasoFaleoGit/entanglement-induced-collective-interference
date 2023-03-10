function c = coeff_int_state_general(R,I,phase,n)

    dim = size(I,1);
    col = size(I,2);
    N = size(I,2);
    n_ext = length(R);                    % In the case the # of channels don't coincides with the order of collective interference (for instance when considering losses with additional beam splitters)
    % To ensure an entangled state for the single BS case:
    if n_ext == 2
        P_index = 1;
    elseif R(1)~=0
        P_index = [1 2:2:n_ext];
    else
        P_index = 2:2:n_ext-1;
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

    if n_ext==2
        for k = 1:dim
            for kk = 1:2:col
                if I(k,kk) == 2
                    c(k) = c(k)*exp(1i*phase);
                end
            end
        end
        return
    end
    parfor k = 1:dim
        for m=P_index
            if R(m)~=0
                if or(m==1,m==n)
                    for kk=1:R(m)
                        if I(k,kk+sum(R(P_index(P_index<m)))) == 2
                            c(k) = c(k)*exp(1i*phase(m==P_index));
                        end
                    end                  
                else
                    for kk=1:2:2*R(m)
                        if I(k,kk+sum(R(P_index(P_index<m)))) == 2
                            c(k) = c(k)*exp(1i*phase(m==P_index));
                        end
                    end
                end
            end
        end
    end
end

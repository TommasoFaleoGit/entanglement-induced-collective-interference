function [bar_c_I,c_I] = norm_coeff_assign_list(R,I,I_transv,phase)
    
    dimI = size(I,1);
    dimI_transv = size(I_transv,1);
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

%     norm_factor = 2^(-sum(P)/2);
%     c_I = (ones(dimI_transv,1)*norm_factor)';
%     bar_c_I = (ones(dimI_transv,1)*norm_factor)';

    c_I = ones(dimI_transv,1)';
    bar_c_I = ones(dimI_transv,1)';
    
    if n==2
        for k=1:dimI_transv
            for kk=1:R(1)
                if I_transv(k,kk) == 2
                    bar_c_I(k) = bar_c_I(k)*exp(1i*phase);
                end
            end
        end

        % multiplicity
        index = [1 1+R(1)];
        mult = zeros(1,dimI_transv);
        for k = 1:dimI_transv
            for kk = index
                v1 = unique(npermutek(I_transv(k,kk:kk+R(kk==index)-1),R(kk==index)),'rows');
                if kk==1
                    v2 = v1;
                else
                    v2 = combvec(v1',v2');
                end
            end
            v2 = flip(v2',2);
            mult(k) = size(v2,1);
%             for kk = dimI:-1:k
%                 for kkk = 1:size(v2,1)
%                     if all(I(kk,:)==v2(kkk,:))
%                         mult(k) = mult(k)+1;
%                     end
%                 end
%             end
        bar_c_I(k) = bar_c_I(k)*sqrt(mult(k));
        end
        bar_c_I = bar_c_I./sqrt(sum(mult));

        % renormalization: coeff. cI from \bar{c}I
        SR = prod(factorial(R));
        for k = 1:dimI_transv
            num = 1;
            r_tot = 1;
            for r = R
                if r~=0
                    v = I_transv(k,r_tot:r_tot+r-1);
                    [~,~,ix] = unique(v);
                    num = num*prod(factorial(accumarray(ix,1).'));
                    v1 = unique(npermutek(I_transv(k,r_tot:r_tot+r-1),r),'rows');
                    if r_tot==1
                        v_support = v1;
                    else
                        v_support = combvec(v1',v_support');
                    end
                end
                r_tot = r_tot + r;
            end
            v_support = flip(v_support',2);
            c_I(k)=bar_c_I(k)*sqrt(num/SR);
        end
        return
    end

%     index = 1;
% 
%     for k = 1:dimI
%         if I(k,1) == 2
%             c(k) = c(k)*exp(1i*phase(index));
%         end
%         index = index + 1;
%         for kk = 2:2:N
%             if I(k,kk) == 2
%                 c(k) = c(k)*exp(1i*phase(index));
%                 index = index + 1;
%             end
%         end
%         index = 1;
%      end
end
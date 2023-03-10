function I_out = I_transversal(R,I)
    
    n = length(R);
    col = size(I,2);
    row = size(I,1);

    if n==2        %only entangled state
        r = R;
        I_support = I;
        index = [1 1+r(1)];

        for k = 1:row
            if k>size(I_support,1)
            else
                for kk = index
                    v1 = unique(npermutek(I_support(k,kk:kk+r(kk==index)-1),r(kk==index)),'rows');
                    if kk==1
                        v2 = v1;
                    else
                        v2 = combvec(v1',v2');
                    end
                end
                v2 = flip(v2',2);
                for kk = size(I_support,1):-1:k+1
                    for kkk = 1:size(v2,1)
                        if all(I_support(kk,:)==v2(kkk,:))
                            I_support(kk,:) = [];
                        end
                    end
                end
            end
        end
    
        I_out = I_support;
    else        % external particles + entangled state
        r = R(2:end-1);
        I_support = I(:,R(1):end-R(end));

        %devi aggiungere la possibilitä di n=4,6 con due particelle alle
        %estremitä non entangled. Per n = 6 farei le cose in modo separato per il
        %primo modo, 2+3 entangled (come prima), 4+5 entangled, 6. Poi in qualche modo con combvec trovare tutte le possibilitä 
    end

end
function I = int_state_list(E,R)

    vec = [1 2];
    vec_flip = flip(vec);

    n = max(E);
    N = length(E);

    if n == 2
        for m = 1:N
            if m == 1
                I = vec;
            elseif m<(N/2 + 1)
                I = combvec(vec,I);
            else
                I = combvec(vec_flip,I);
            end
        end
        I = flip(I',2);
        
        for m = 1:N/2
            I = I(find(I(:,m)~=I(:,m+R(1))==1),:);
        end
        
        return
    end

    for k = 1:n
        if k==1
            I = combvec(ent_vec,pure_vec);
        else
            I = combvec(ent_vec,I);
        end
    end
    I = flip(combvec(pure_vec,I)',2);
end
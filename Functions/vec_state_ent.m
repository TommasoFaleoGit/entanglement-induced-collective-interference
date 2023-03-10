function v = vec_state_ent(R,I,i1,i2)
    
    r = size(I,1);
    c = size(I,2);
    v = zeros(r,2^c)';
    n = length(R);

    if n==2
        for row = 1:r
            for col = c:-1:(c/2 + 1)
                if col==c
                    if I(row,col)==2
                        vec = kron(i1,i2);
                        v(1:length(vec),row) = vec;
                    else
                        vec = kron(i2,i1);
                        v(1:length(vec),row) = vec;
                    end
                else
                    if I(row,col)==2
                        vec = kron(i1,i2);
                        v(1:(2^(2*(c-col+1))),row) = kron(vec,v(1:(2^(2*(c-col))),row));
                    else
                        vec = kron(i2,i1);
                        v(1:(2^(2*(c-col+1))),row) = kron(vec,v(1:(2^(2*(c-col))),row));
                    end
                end
            end
        end
    end


    for row = 1:r
        for col = c:-1:1
            if col==c
                if I(row,col)==1
                    v(1:length(i1),row) = i1;
                else
                    v(1:length(i2),row) = i2;
                end
            else
                if I(row,col)==1
                    v(1:(2^(c-col+1)),row) = kron(i1,v(1:(2^(c-col)),row));
                else
                    v(1:(2^(c-col+1)),row) = kron(i2,v(1:(2^(c-col)),row));
                end
            end
        end
    end
    v = v';
end
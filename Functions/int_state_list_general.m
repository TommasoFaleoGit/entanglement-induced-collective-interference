function I = int_state_list_general(N,R)
%Calculation of the internal state assignment lists for different combinations of the input internal states. For example the state:
%
%               |H>(|V>+|H>) := |i1>(|i2>+|i1>)
%
%gives raise to the combinations:
%
%                   |i1>|i2>+|i1>|i1>,
%
%which in terms of the internal assignment lists can be written as two internal lists:
%
%                {I} = {(i1,i2), (i1,i1)}.
%
%These two possibilities will be two rows of the output matrix I = [1 2; 1 1]. 
%If a 2-mode unitary is considered, then the internal states will be of entangled states (many entangled states as
%number of particle pairs). For example, the N=4, n=2 state gives the following state:
%
%               1/2*(|i1>|i2>+exp(phi)|i2>|i1>)*(|i1>|i2>+exp(phi)|i2>|i1>),
%
%and to the following internal assignment lists:
%
%               {I}={(1,2,1,2),(1,2,2,1),(2,1,1,2),(2,1,2,1)}
    
    n = length(R);
    pure_vec = [1 2];
    ent_vec = [2 1;1 2];

    if n>2
        if R(1)>=1
            I = pure_vec;
            if R(1)>1
                for k = 2:R(1)
                    I = combvec(pure_vec,I);
                end
            end
        elseif R(end)==N
            I = pure_vec;
            for k = 2:N
                    I = combvec(pure_vec,I);
            end
            I = flip(I',2);
            return
        else
            I = ent_vec;
        end
        if R(1)~=0
            for k = 2:2:length(R)
                if R(k)>=1
                    if k<length(R)
                        for kk = 1:R(k)
                            I = combvec(ent_vec,I);
                        end
                    else
                        for kk = 1:R(k)
                            I = combvec(pure_vec,I);
                        end
                    end
                end
            end
        else
            if R(2)>1
                for kk = 2:R(2)
                    I = combvec(ent_vec,I);
                end
            end
            for k = 4:2:length(R)
                if R(k)>=1
                    if k<length(R)
                        for kk = 1:R(k)
                            I = combvec(ent_vec,I);
                        end
                    else
                        for kk = 1:R(k)
                            I = combvec(pure_vec,I);
                        end
                    end
                end
            end
        end
    else
        I = ent_vec;
        for k = 2:R(1)
            I = combvec(ent_vec,I);
        end
        I = flip(I',2);
        return
    end
    I = flip(I',2);
end
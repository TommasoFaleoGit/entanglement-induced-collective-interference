function [I,I_transv,bar_cI,cI] = int_state_old(R)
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
    modR = prod(factorial(R));

    if n == 2
        %%Evaluation of the possible internal states of particles in just one mode
        I = pure_vec;
        k = 1;
        while k<R(1)
            I = combvec(pure_vec,I);
            k = k + 1;
        end
        I = flip(I',2);

        %%Evaluation of the transversal
        row = size(I,1);
        I_support = I;

        for k = 1:row
            if k>size(I_support,1)
            else
                v1 = unique(npermutek(I_support(k,1:R(1)),R(1)),'rows');
                v1 = flip(v1',2);
                for kk = size(I_support,1):-1:k+1
                    for kkk = 1:size(v1,1)
                        if all(I_support(kk,:)==v1(kkk,:))
                            I_support(kk,:) = [];
                        end
                    end
                end
            end
        end
        
        mult = zeros(1,size(I_support,1));
        for k = 1:size(I_support,1)
            v1 = unique(npermutek(I_support(k,1:R(1)),R(1)),'rows');
            mult(k) = size(v1,1);
        end

        I = [I (I-1)-(I-2)*2];

        I_transv = [I_support (I_support-1)-(I_support-2)*2];        

        %%Coefficients
        bar_cI = sqrt(mult./(2^R(1)));

        modRI = ones(1,size(I_support,1));
        for k = 1:2
            modRI = modRI.*((factorial(sum(I_support==k,2))).^2)';
        end

        cI = bar_cI.*sqrt(modRI/modR);
        
%         for k=1:size(I_transv,1)
%             for kk=1:R(1)
%                 if I_transv(k,kk) == 2
%                     bar_cI(k) = bar_cI(k)*exp(1i*phase);
%                     cI(k) = cI(k)*exp(1i*phase);
%                 end
%             end
%         end

    else %%%%%%%%%%%%%%%%%%  n>2 modes  %%%%%%%%%%%%%%%%%%

        index = [1 2:2:n];
        norm_fact = 2^sum(R(index));
        maxR = max(R);
        combI = zeros(2^maxR,maxR,length(index));
        IotaI = zeros(2^maxR,maxR,length(index));

        for j = index
            combI_support = pure_vec;
            kk = 1;
            
            while kk<R(j)
                combI_support = combvec(pure_vec,combI_support);
                kk = kk + 1;
            end
            combI_support = flip(combI_support',2);

            %%Evaluation of the transversal
            row = size(combI_support,1);
            combI_transv = combI_support;
    
            for k = 1:row
                if k>size(combI_transv,1)
                else
                    v1 = unique(npermutek(combI_transv(k,1:R(j)),R(j)),'rows');
                    v1 = flip(v1',2);
                    for kk = size(combI_transv,1):-1:k+1
                        for kkk = 1:size(v1,1)
                            if all(combI_transv(kk,:)==v1(kkk,:))
                                combI_transv(kk,:) = [];
                            end
                        end
                    end
                end
            end
            
            if or(j==1,j==index(end))
                dimI(j==index,:) = [size(combI_support,1),size(combI_support,2)];
                dimIota(j==index,:) = [size(combI_transv,1),size(combI_transv,2)];
 
                combI(1:size(combI_support,1),1:size(combI_support,2),j==index) = combI_support;
                IotaI(1:size(combI_transv,1),1:size(combI_transv,2),j==index) = combI_transv;
            else
                dimI(j==index,:) = [size(combI_support,1),2*size(combI_support,2)];
                dimIota(j==index,:) = [size(combI_transv,1),2*size(combI_transv,2)];

                combI(1:size(combI_support,1),1:2*size(combI_support,2),j==index) = [combI_support (combI_support-1)-(combI_support-2)*2];
                IotaI(1:size(combI_transv,1),1:2*size(combI_transv,2),j==index) = [combI_transv (combI_transv-1)-(combI_transv-2)*2];
            end
        end

        for j = index
            if j == 1
                I = combI(1:dimI(j,1),1:dimI(j,2),j);
                Iota = IotaI(1:dimIota(j,1),1:dimIota(j,2),j);
            else
                I = combvec(I',combI(1:dimI(j==index,1),1:dimI(j==index,2),j==index)')';
                Iota = combvec(Iota',IotaI(1:dimIota(j==index,1),1:dimIota(j==index,2),j==index)')';
            end
        end

        I = flip(I,2);
        Iota = flip(Iota,2);
        
        comb_multI = zeros(size(Iota,1),1);
        for j = 1:size(Iota,1)
            for k = index
                if k == 1
                    v1 = unique(npermutek(Iota(j,1:R(k)),R(k)),'rows');
                elseif k == index(end)
                    v2 = unique(npermutek(Iota(j,sum(R(1:k-1))+1:sum(R(1:k))),R(k)),'rows');
                    v1 = combvec(v1',v2')';
                else
                    v2 = unique(npermutek(Iota(j,sum(R(1:k-1))+1:sum(R(1:k))),R(k)),'rows');
                    v2 = [v2 (v2-1)-(v2-2)*2];
                    v1 = combvec(v1',v2')';
                end
            end
            comb_multI(j) = size(v1,1);
        end

        bar_cI = sqrt(comb_multI./norm_fact);
        
        modRI = ones(length(bar_cI),1);

        for k = 1:n
            for kk = 1:2
                if k==1
                    modRI = modRI.*(factorial(sum(Iota(:,1:R(1))==kk,2)));
                else
                    modRI = modRI.*(factorial(sum(Iota(:,sum(R(1:k-1))+1:sum(R(1:k)))==kk,2)));
                end
            end
        end
        
        I_transv = Iota;
        cI = bar_cI.*sqrt(modRI/modR);

%         parfor k = 1:size(I_transv,1)
%             for m=index
%                 if R(m)~=0
%                     if or(m==1,m==n)
%                         for kk=1:R(m)
%                             if I_transv(k,kk+sum(R(index(index<m)))) == 2
%                                 bar_cI(k) = bar_cI(k)*exp(1i*phase(m==index));
%                                 cI(k) = cI(k)*exp(1i*phase(m==index));
%                             end
%                         end                  
%                     else
%                         for kk=1:2:2*R(m)
%                             if I_transv(k,kk+sum(R(index(index<m)))) == 2
%                                 bar_cI(k) = bar_cI(k)*exp(1i*phase(m==index));
%                                 cI(k) = cI(k)*exp(1i*phase(m==index));
%                             end
%                         end
%                     end
%                 end
%             end
%         end

    end
end
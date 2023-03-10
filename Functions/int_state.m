function [I,I_transv,bar_cI,cI] = int_state(R)
    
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
       

    else %%%%%%%%%%%%%%%%%%  n>2 modes  %%%%%%%%%%%%%%%%%%

        index = [1 2:2:n];
        norm_fact = 2^sum(R(index));
        maxR = max(R);
        combI = zeros(2^maxR,maxR,length(index));
        IotaI = zeros(2^maxR,maxR,length(index));

        for j = index
            if R(j)>0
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
                        v1 = flip(v1',2)';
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
        end

        for j = index
            if R(1)>0
                if j == 1
                    I = combI(1:dimI(j,1),1:dimI(j,2),j);
                    Iota = IotaI(1:dimIota(j,1),1:dimIota(j,2),j);
                elseif and(j>1,R(j)>0)
                    I = combvec(I',combI(1:dimI(j==index,1),1:dimI(j==index,2),j==index)')';
                    Iota = combvec(Iota',IotaI(1:dimIota(j==index,1),1:dimIota(j==index,2),j==index)')';
                end
            elseif and(R(1)==0,R(2)>0)
                if j == 2
                    I = combI(1:dimI(j,1),1:dimI(j,2),j);
                    Iota = IotaI(1:dimIota(j,1),1:dimIota(j,2),j);
                elseif and(j>2,R(j)>0)
                    I = combvec(I',combI(1:dimI(j==index,1),1:dimI(j==index,2),j==index)')';
                    Iota = combvec(Iota',IotaI(1:dimIota(j==index,1),1:dimIota(j==index,2),j==index)')';
                end
            else
                if j == 3
                    I = combI(1:dimI(j,1),1:dimI(j,2),j);
                    Iota = IotaI(1:dimIota(j,1),1:dimIota(j,2),j);
                elseif and(j>3,R(j)>0)
                    I = combvec(I',combI(1:dimI(j==index,1),1:dimI(j==index,2),j==index)')';
                    Iota = combvec(Iota',IotaI(1:dimIota(j==index,1),1:dimIota(j==index,2),j==index)')';
                end
            end
        end

        %I = flip(I,2);
        %Iota = flip(Iota,2);
        
        comb_multI = zeros(size(Iota,1),1);

        for j = 1:size(Iota,1)
            v1 = 0;
            for k = index
                if and(k == 1, R(k)>0)
                    v1 = unique(npermutek(Iota(j,1:R(k)),R(k)),'rows');
                elseif and(k == index(end), R(k)>0)
                    v2 = unique(npermutek(Iota(j,sum(R(1:k-1))+1:sum(R(1:k))),R(k)),'rows');
                    v1 = combvec(v1',v2')';
                elseif and(and(1<k,k<index(end)),R(k)>0)
                    v2 = unique(npermutek(Iota(j,sum(R(1:k-1))+1:sum(R(1:k))),R(k)),'rows');
                    v2 = [v2 (v2-1)-(v2-2)*2];
                    if v1 == 0
                        v1 = v2;
                    else
                        v1 = combvec(v1',v2')';
                    end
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

    end
end
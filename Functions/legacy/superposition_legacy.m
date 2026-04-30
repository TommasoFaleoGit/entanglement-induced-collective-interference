function Omega = superposition_legacy(R,SigmaR,indexR,I_transv,c_I,i1,i2)
% SUPERPOSITION_LEGACY  Reference (slow) implementation of superposition.
%   Kept for numerical comparison against the optimised superposition. See
%   Functions/test_superposition.m. The two implementations must agree to
%   ~machine precision on every R; otherwise something is wrong with the
%   optimised version.

    p = size(I_transv,2);
    n = length(R);
    N = sum(R);

    rSigma = size(SigmaR,1);
    rTransv = size(I_transv,1);

    Omega = zeros(rSigma,2^p);

    if n==2
        index = [1 1+R(1)];
        for nu = 1:rSigma
            for I = 1:rTransv
                for kk = index
                    [v1,indexv1] = unique(npermutek(I_transv(I,kk:kk+R(kk==index)-1),R(kk==index)),'rows');
                    if kk==1
                        v2 = v1;
                        indexv2 = indexv1;
                    else
                        v2 = combvec(v1',v2');
                        indexv2 = combvec(indexv1',indexv2');
                    end
                end
                v2 = flip(v2',2);
                indexv2 = flip(indexv2',2); %#ok<NASGU>
                for kk = 1:size(v2,1)
                    Omega(nu,:) = Omega(nu,:) + c_I(I)*vec_perm(indexR,v2(kk,:),i1,i2,nu);
                end
            end
        end
    else
        index = [1 2:2:(n-1) n];

        for nu = 1:rSigma
            for I = 1:rTransv
                v2 = 0;
                for kk = index
                    if and(kk == 1, R(kk)>0)
                        v2 = unique(npermutek(I_transv(I,1:R(kk)),R(kk)),'rows');
                    elseif and(kk == index(end), R(kk)>0)
                        v1 = unique(npermutek(I_transv(I,sum(R(1:kk-1))+1:sum(R(1:kk))),R(kk)),'rows');
                        v2 = combvec(v2',v1')';
                    elseif and(and(1<kk,kk<index(end)),R(kk)>0)
                        for kkk = [kk, kk+1]
                            v1 = unique(npermutek(I_transv(I,sum(R(1:kkk-1))+1:sum(R(1:kkk))),R(kkk)),'rows');
                            if v2 == 0
                                v2 = v1;
                            else
                                v2 = combvec(v2',v1')';
                            end
                        end
                    end
                end

                for kk = 1:size(v2,1)
                    Omega(nu,:) = Omega(nu,:) + c_I(I)*vec_perm(indexR,v2(kk,:),i1,i2,nu);
                end
            end
        end
    end
end

function [Sigma, index_out] = transversal_pol_mode(R,N)
    
    r = size(R,1);
    
    for k = 1:r
        E = assignment_list(R(k,:),N);
        [Sigma_supp, indexR] = npermutek(E,N);
        [Sigma_supp,index] = unique(Sigma_supp,'rows');
        index_out_supp = indexR(index,:);
        
        r_k(k) = size(Sigma_supp,1);

        Sigma(1:r_k(k),1:N,k) = Sigma_supp;
        index_out(1:r_k(k),1:N,k) = index_out_supp;        

    end
end
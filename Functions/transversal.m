function [Sigma, index_out] = transversal(R,N)
    
    E = assignment_list(R,N);
    [Sigma, indexR] = npermutek(E,N);
    [Sigma,index] = unique(Sigma,'rows');
    index_out = indexR(index,:);

end
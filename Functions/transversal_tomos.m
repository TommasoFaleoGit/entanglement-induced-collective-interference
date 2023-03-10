function Sigma = transversal_tomos(R)
    
    Sigma = struct('AssignmentList', [], 'Transversal',[], 'IndexTransversal', []);
    E = assignment_list_tomos(R);
    for k = 1:size(E,1)
        assignment_list = cell2mat(E(k,1));
        N = sum(R(k,:),2);
        [Sigma_supp, indexR] = npermutek(assignment_list,N);
        [Sigma_supp, index] = unique(Sigma_supp,'rows');
        index_out = indexR(index,:);

        Sigma(k).AssignmentList = assignment_list;
        Sigma(k).Transversal = Sigma_supp;
        Sigma(k).IndexTransversal = index_out;
    end

end
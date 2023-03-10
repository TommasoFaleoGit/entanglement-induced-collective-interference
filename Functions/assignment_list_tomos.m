function J = assignment_list_tomos(D)

    if ~isstruct(D)
        r = size(D,1);
        c = size(D,2);
    
        J = {};
        J_supp = [];
        kk = 1;
    
        for row = 1:r
            for k = 1:c
                if D(row,k)==1
                    J_supp = vertcat(J_supp, k);
                    kk = kk + 1;
                elseif D(row,k)>1 
                    K = D(row,k);
                    for j = 1:K
                        J_supp = vertcat(J_supp, k);
                        kk = kk+K;
                    end
                elseif D(row,k)==0
                end
            end
            J = vertcat(J, {J_supp(:,1)'});
            J_supp = [];
            kk = 1;
        end
    else
        size_struct = length(D);
        J = struct('AssignmentList',{});
        for s = 1:size_struct
            r = size(D(s).OccupationList,1);
            c = size(D(s).OccupationList,2);
        
            J_supp = [];
            kk = 1;
        
            for row = 1:r
                for k = 1:c
                    if D(s).OccupationList(row,k)==1
                        J_supp = vertcat(J_supp, k);
                        kk = kk + 1;
                    elseif D(s).OccupationList(row,k)>1 
                        K = D(s).OccupationList(row,k);
                        for j = 1:K
                            J_supp = vertcat(J_supp, k);
                            kk = kk+K;
                        end
                    elseif D(s).OccupationList(row,k)==0
                    end
                end
                J(s).AssignmentList(row,:) = {J_supp(:,1)'};
                J_supp = [];
                kk = 1;
            end
        end
    end

end
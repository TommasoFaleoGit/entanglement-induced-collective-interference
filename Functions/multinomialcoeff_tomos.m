function C = multinomialcoeff_tomos(R)
    
    if ~isstruct(R)
        r = size(R,1);
        C = ones(r,1);
    
        R = double(R);
    
        for row = 1:r
            N = sum(R(row,:),2);
            den = prod(factorial(R(row,:)));
            C(row) = factorial(N)/den;
        end
    else
        size_struct = length(R);
        C = struct('Cardinality',[]);
        for s = 1:size_struct
            r = size(R(s).OccupationList,1);
            C(s).Cardinality = ones(r,1);
        
            %R = double(R);
        
            for row = 1:r
                N = sum(R(s).OccupationList(row,:),2);
                den = prod(factorial(R(s).OccupationList(row,:)));
                C(s).Cardinality(row) = factorial(N)/den;
            end
        end
    end

end
 
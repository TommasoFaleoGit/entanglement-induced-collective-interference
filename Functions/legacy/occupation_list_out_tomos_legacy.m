function S = occupation_list_out_tomos_legacy(R,n)
    % n is the number of modes for the unextended unitary
    % R is the mode occupation list of the state (if losses are considered
    % then is R_ext)

    S = struct('OccupationList',[]);

    n_ext = size(R,2);
    n_ratio = n_ext/n;
    R_pair = zeros(1,n_ext/2);

    index = 1:2:size(R,2);

    for k = 1:size(R,1)
        for r = index
            R_pair(index==r) = R(k,r)+R(k,r+1);
        end
    
        R_pair_reduced = R_pair(1:n_ratio:end);
    
        for r = 1:length(R_pair)%length(R_pair_reduced)
            if r==1
                s_comb = combinator(int8(max(R_pair(r))+1),n_ratio)-1; %R_pair_reduced
                s_logic = sum(s_comb,2)==max(R_pair(r)); %R_pair_reduced
                S_supp = s_comb(s_logic,:);
            else
                s_comb = combinator(int8(max(R_pair(r))+1),n_ratio)-1;  %R_pair_reduced
                s_logic = sum(s_comb,2)==max(R_pair(r));  %R_pair_reduced
                S_support = s_comb(s_logic,:);
                S_supp = combvec(S_support',S_supp')';
            end
        end
        S_supp = flip(S_supp,2);
        S(k).OccupationList = S_supp;
    end

    warning('off','all')
    warning

end
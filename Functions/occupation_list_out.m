function S = occupation_list_out(R,n)
    % n is the number of modes for the unextended unitary
    % R is the mode occupation list of the state (if losses are considered
    % then is R_ext)

    n_ext = length(R);
    n_ratio = n_ext/n;
    R_pair = zeros(1,length(R)/2);

    index = 1:2:length(R);

    for r = index
        R_pair(index==r) = R(r)+R(r+1);
    end

    R_pair_reduced = R_pair(1:n_ratio:end);

    for r = 1:length(R_pair_reduced)
        if r==1
            s_comb = combinator(int8(max(R_pair_reduced(r))+1),2*n_ratio)-1;
            s_logic = sum(s_comb,2)==max(R_pair_reduced(r));
            S = s_comb(s_logic,:);
        else
            s_comb = combinator(int8(max(R_pair_reduced(r))+1),2*n_ratio)-1;
            s_logic = sum(s_comb,2)==max(R_pair_reduced(r));
            S_support = s_comb(s_logic,:);
            S = combvec(S_support',S')';
        end
    end

    S = flip(S,2);

    warning('off','all')
    warning

end
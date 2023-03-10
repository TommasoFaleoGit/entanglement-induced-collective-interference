function S = occupation_list_out_pol(R,n)

    index = 1:2:n/2;
%     N_group = zeros(1,length(index));
    R_pair = zeros(1,length(index));

%     for k = 1:length(index)
%         N_group(k) = sum(R(index(k):index(k)+1));
%     end
%     
%     N = max(N_group);
% 
%     s_comb = combinator(int8(N+1),n)-1;
%     s_logic = sum(s_comb,2)==N;
%     
%     S = s_comb(s_logic,:);

    for r = index
        R_pair(index==r) = R(r)+R(r+1);
    end

    for r = 1:length(R_pair)
        if r==1
            s_comb = combinator(int8(R_pair(r)+1),4)-1;%4-->2*R_pair before
            s_logic = sum(s_comb,2)==R_pair(r);
            S = s_comb(s_logic,:);
        else
            s_comb = combinator(int8(R_pair(r)+1),4)-1; %4-->2*R_pair before
            s_logic = sum(s_comb,2)==R_pair(r);
            S_support = s_comb(s_logic,:);
            S = combvec(S_support',S')';
        end
    end

    warning('off','all')
    warning
end
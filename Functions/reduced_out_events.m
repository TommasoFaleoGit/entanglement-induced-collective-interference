function S_out = reduced_out_events(n,S)
    
    index = 1:n/2;
    index_out = zeros(1,n);
    fib_vec = zeros(1,n/2);

    fib_vec(1) = 1;
    fib_vec(2) = 1;
    for k = index(3:end)
        fib_vec(k) = fib_vec(k-2) + fib_vec(k-1);
    end

    for k = index
        if k==1
            index_out(k) = fib_vec(k);
            index_out(k+1) = fib_vec(k)+1;
        else
            index_out(2*k-1) = 6*fib_vec(k)+1;
            index_out(2*k) = 6*fib_vec(k)+2;
        end
    end

    S_out = S(:,index_out);
end
function [pc,phi] = CoincCollectiveInt(R,phi_min,phi_max,n_point)
    
    n = length(R);
    N = sum(R);

    if n==2
        phase = 0;
    else
        phase = [0 zeros(1,(n-2)/2) 0];
    end

    % Single-particle unitary matrix
    U_bs = [1 1;
            1 -1]/sqrt(2);
    U = kron(eye(n/2),U_bs);
    
    % Input state: mode occupation and mode assignment lists
    E = assignment_list(R,N);

    % Normalization factor input state
    R_mod = multinomialcoeff(N,R);

    % Permutations of the mode occupation list and transversal Σ(R)
    [SigmaR, indexR] = transversal(R,N);

    % Output states in terms of the mode occupation and mode assignment lists
    S = occupation_list_out(R,n);
    
    % Normalization factors output states
    S_mod = multinomialcoeff(N,S);

    % Internal states
    % Basis vector states
    i1 = [1 0]';
    i2 = [0 1]';

    % Internal assignment list and vector state
    [I,I_transv,raw_bar_cI,raw_cI] = int_state(R);
    [c_I,bar_c_I] = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase);

    % Coincidence index
    index_coinc = find(sum(S>=ones(n,1)',2)==n);

    % n-fold coincidence vs collective phase
    delta_phi = n_point^(-1);
    pc = zeros(1/delta_phi,length(index_coinc));
    phi = linspace(phi_min,phi_max,1/delta_phi);
    
    F_c = assignment_list(S(index_coinc,:),N);
    
    WaitMessage = parfor_wait(delta_phi^(-1), 'Waitbar', true);
    
    parfor k=1:delta_phi^(-1)
        phase_iter = [phi(k) zeros(1,n-2)];
        c_I_iter = phaseAddition(R,I_transv,raw_cI,raw_bar_cI,phase_iter);
        Omega_iter = superposition(R,SigmaR,indexR,I_transv,c_I_iter,i1,i2);
        rho_e_iter = rho_coeff(SigmaR,Omega_iter,R_mod);
        pc(k,:) = prob_vec(indexR,S_mod(index_coinc),rho_e_iter,U,E,F_c);
        WaitMessage.Send;
        pause(0.00001);
    end
    WaitMessage.Destroy
    pc_vec_red = sum(pc,2);
    
    figure()
    plot(phi,pc_vec_red,'o')
    xlabel('\phi_{coll}')
    ylabel('p_c')
end
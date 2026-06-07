function [u0,U,exitflag,eta0,solve_time] = mpc_solve(x0,H,R,A,B,C,u_min,u_max,y_max,Dy_ref)
%   The optimization variable is z = [U; eta], where eta >= 0 softens
%   the output safety constraint.

    tic;

    x0 = x0(:);
    n = size(A,1);
    m = size(B,2);
    p = size(C,1);

    if isscalar(R)
        R = R*eye(m);
    end

    if isscalar(u_min)
        u_min = u_min*ones(m,1);
    end
    if isscalar(u_max)
        u_max = u_max*ones(m,1);
    end

    Pi = zeros(p*H,n);
    W = zeros(p*H,m*H);

    for i = 1:H
        row = (i-1)*p + (1:p);
        Pi(row,:) = C*(A^i);

        for j = 1:i
            col = (j-1)*m + (1:m);
            W(row,col) = C*(A^(i-j))*B;
        end
    end

    Rbar = kron(eye(H),R);
    M = W'*W + Rbar;

    FU = 2*M;
    fU = 2*W'*Pi*x0;

    if isscalar(Dy_ref)
        Dy_ref_vec = Dy_ref*ones(p*H,1);
    else
        Dy_ref_vec = Dy_ref(:);
    end

    if isscalar(y_max)
        y_max_vec = y_max*ones(p*H,1);
    else
        y_max_vec = y_max(:);
    end

    % Slack penalty: increase rho2 if y violates the safety limit too much.
    rho1 = 1e3;
    rho2 = 1e5;

    nU = m*H;
    nEta = p*H;

    F = blkdiag(FU, 2*rho2*eye(nEta));
    f = [fU; rho1*ones(nEta,1)];

    % Predicted output in shifted variables:
    % Y = W*U + Pi*x0 + Dy_ref <= y_max + eta
    Aineq = [W, -eye(nEta)];
    bineq = y_max_vec - Pi*x0 - Dy_ref_vec;

    lbU = repmat(u_min,H,1);
    ubU = repmat(u_max,H,1);
    lb = [lbU; zeros(nEta,1)];
    ub = [ubU; inf(nEta,1)];

    options = optimoptions('quadprog','Display','off');
    [z,~,exitflag] = quadprog(F,f,Aineq,bineq,[],[],lb,ub,[],options);

    if isempty(z)
        U = zeros(nU,1);
        u0 = zeros(m,1);
        eta0 = NaN;
    else
        U = z(1:nU);
        eta = z(nU+1:end);
        u0 = U(1:m);
        eta0 = eta(1);
    end

    solve_time = toc;
end
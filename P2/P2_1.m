
A = 1.2;
B = 1;
Q = 1;
R = 10000; % variar em varias ordens de gradeza mas o que interesa e a diferanla da ordem de grandeza entre ele e q 
C = sqrt(Q);
N = 90; % maximum size of horizon

KRH = zeros(1,N);
for H = 1:N
    %H = 4; % Size of horizon
    
    % Precompute the first column: [Cb, CAb, CA²b, ..., CA^(H-1)b]
    first_col = zeros(H, 1);
    for k = 0:H-1
        first_col(k+1) = C * (A^k) * B;
    end
        
    % Build Toeplitz lower triangular matrix from first column
    W = tril(toeplitz(first_col));
    
    N_pi = zeros(H, 1);
    for i = 1:H
        N_pi(i) = C * (A^i);
    end
    
    I = eye(H);
    
    M = transpose(W)*W + R * I;
    
    e1 = zeros(H,1);
    e1(1) = 1;
    KRH(H) = e1' * (M \ (W' * N_pi));
end    

plot(KRH);
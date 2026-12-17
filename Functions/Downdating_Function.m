    function [V,W,H]=Downdating_Function(z,VU,WU,HU)
    % This function takes an N-by-N solution obtained through the updating
    % procedure. More precisely, it receives the computed biorthogonal pair
    % WU and VU, the recurrence matrix HU, and the corresponding set of N nodes.
    %
    % Output:
    % The function deflates the last node and reduces the matrices HU, WU, and
    % VU, yielding a solution to the inverse eigenvalue problem of size
    % (N-1)-by-(N-1).
    
    
    N=length(z);
    %%%We aim to remove one of the nodes z(N), i.e., the last node
    H=HU;
    V=VU;
    W=WU;
    
    % x is a ROW vector (left eigenvector approximation)
    x = V(end,:);
    
    m = N;
    
    % === Step 1: scaling parameter ===
    
    cand1 = max( abs(x(1:m-2) ./ x(m-1)).^(1 ./ (m-(1:m-2)-1)) );
    cand2 = max( abs(x(1:m-2) ./ x(m)).^(1 ./ (m-(1:m-2))) );
    
    d = max( min([cand1, cand2]), 1 );
    d = 2^round(log2(d));
    
    % === Step 2: scaling ===
    
    D = diag(d.^(0:m-1));
    
    % IMPORTANT: for row vectors, scaling is on the RIGHT
    HD = D \ H * D;     % = D^{-1} H D
    
    xD = x * D;
    xD = xD / norm(xD, 2);
    
    % === Step 3: inverse iteration (row form) ===
    
    yD = xD / (HD - z(end)*eye(m));
    yD = yD / norm(yD, 2);
    
    % === Step 4: undo scaling ===
    
    x_new = yD / D;
    x_new = x_new / norm(x_new, 2);
    
    %%%%%Compute H'-\lambda I
    H_hat=H-z(end)*eye(N);
    
    % % Take the lower-left (N-1) x (N-1) block of H_hat.
    H_small=H_hat(1:end-1,2:end);
    % % Right-hand side e1 = [1; 0; ...; 0].
    b = zeros(1,N-1);
    b(1) = 1;
    % % Solve H_small y = b.
    y = b/H_small;
    % % Extend y so that x and y have the same length.
    y = [y 0];
    
    %The initial vectors
    e1=zeros(N,1);
    e1(1)=1;
    e2=zeros(N,1);
    e2(2)=1;
    e=[e1 e2];
    % %Make N-2 zeros in y
    n=N;
    Q_hat1 = eye(n);
    for i = n-1:-1:2
        E = eliminator_2x2(y, i-1, i);
        y([i-1,i]) = y([i-1,i])*E;
        x_new([i-1,i]) = x_new([i-1,i])*E;
        Q_hat1(:,[i-1,i]) = Q_hat1(:,[i-1,i])*E;
        H([i-1,i],:) = E\H([i-1,i],:);
        H(:,[i-1,i]) = H(:,[i-1,i])*E;
        e([i-1,i],:) = E'*e([i-1,i],:);
        e1([i-1,i],:) = E\e1([i-1,i],:);
        V(:,[i-1,i]) = V(:,[i-1,i])*E;
        W(:,[i-1,i]) = W(:,[i-1,i])/E';
    end
    %         %%%%% We make N-1 zeros in x now
    Q_hat2 = eye(n);
    for i = n:-1:2
        E = eliminator_2x2(x_new, i-1, i);
        x_new([i-1,i]) = x_new([i-1,i])*E;
        y([i-1,i]) = y([i-1,i])*E;
        Q_hat2(:,[i-1,i]) = Q_hat2(:,[i-1,i])*E;
        H([i-1,i],:) = E\ H([i-1,i],:);
        H(:,[i-1,i]) = H(:,[i-1,i])*E;
        e([i-1,i],:) = E'*e([i-1,i],:);
        e1([i-1,i],:) = E\e1([i-1,i],:);
        V(:,[i-1,i]) = V(:,[i-1,i])*E;
        W(:,[i-1,i]) = W(:,[i-1,i])/E';
    end
    
    
    x= W(end,:)';% the right eigenvector of the eigenvalue z(N)
    
    %We do one step inverse iteration to get a more exact eigenvector
    m = N;
    % First candidate: max over i <= m-2 of (|x_i / x_{m-1}|)^(1 / (m-i-1))
    cand1 = max( abs(x(1:m-2) ./ x(m-1)).^(1 ./ (m-(1:m-2)-1)) );
    
    % Second candidate: max over i <= m-2 of (|x_i / x_m|)^(1 / (m-i))
    cand2 = max( abs(x(1:m-2) ./ x(m)).^(1 ./ (m-(1:m-2))) );
    
    % Take min of the two, then max with 1
    d = max( min([cand1, cand2]), 1 );
    
    % Round d to the nearest power of 2
    d = 2^round(log2(d));
    
    % Construct scaling matrix D = diag(1, d, d^2, ..., d^(m-1))
    D = diag(d.^(0:m-1));
    
    % Scaled matrix and normalized vector
    HD = D * H / D;
    xD = D * x;
    xD = xD / norm(xD, 2);
    %now we do one step inverse iteration
    yD = (HD - z(end)*eye(m)) \ xD;
    
    % Normalize
    yD = yD / norm(yD, 2);
    
    % === Step 3: undo scaling ===
    x_new = D \ yD;
    x_new = x_new / norm(x_new, 2);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %%%%%Computing the matrix Q (Q is the multiplication of the
    %%%%%rotations). We make Q in a way that Q x=e_{1}
    
    n=N;
    Q_hat = eye(n);
    for i = n:-1:2
        E = eliminator_2x2L(x_new, i-1, i);
        x_new([i-1,i]) = E * x_new([i-1,i]);
        Q_hat([i-1,i],:) = E*Q_hat([i-1,i],:);
        H([i-1,i],:) = E*H([i-1,i],:);
        H(:,[i-1,i]) = H(:,[i-1,i])/E;
        e([i-1,i],:) = E'\e([i-1,i],:);
        e1([i-1,i],:) = E*e1([i-1,i],:);
        V(:,[i-1,i]) = V(:,[i-1,i])/E;
        W(:,[i-1,i]) = W(:,[i-1,i])*E';
    end
    
    %%%%
    if N==3
        [L21, e11] = eliminate_element(e, 3, 1);
        L=L21;
        %v=inv(L)'*v;
    
        W=W*inv(L);
        V=V*L';
        e=L*e;
        e1=inv(L)'*e1;
        H=inv(L)'*H*L';
    
    else
    
        %Removing unwanted elements
        [L21, e11] = eliminate_element(e, 3, 1);
        [L22, e21] = eliminate_element(e11, 4, 2);
        L=L22*L21;
        %v=inv(L)'*v;
    
        W=W*inv(L);
        V=V*L';
        e=L*e;
        e1=inv(L)'*e1;
        H=inv(L)'*H*L';
    
        %Bulge chasing procedure
        for i=1:N-4
    
            [UZ , H] = compute_elimination_matrix_with_prev_pivot(H, i+1, 5+(i-1));
            H=inv(UZ)*H;
    
            e=UZ'*e;
            e1=inv(UZ)*e1;
            W=W*inv(UZ)';
            V=V*UZ;
        end
    
    end
    
    %The permutation step
    P = eye(n);
    P = P([end 1:end-1], :);
    W=P*W;
    V=P*V;
    
    
    % % % % %%%%%Now we can extract all the matrices of the downdating problem from H_tilde and Q_tilde
    H_down=H(2:n,2:n);
    W_down=W(2:n,2:n);
    V_down=V(2:n,2:n);
    
    %  %%%Scaling the vectors of W and V
    D_w=zeros(n-1,n-1);
    D_v=zeros(n-1,n-1);
    for kk=1:n-1
        beta=sqrt(norm(W_down(:,kk),2)/norm(V_down(:,kk),2));
        D_w(kk,kk)=1/beta;
        D_v(kk,kk)=beta;
    end
    W=W_down*D_w';
    V=V_down*D_v;
    H=D_w*H_down*D_v;
    
    end
    
    % Functions
    function [U ,A_new]= compute_elimination_matrix_with_prev_pivot(A, i, j)
    % compute_elimination_matrix_with_prev_pivot computes an elementary
    % column elimination matrix U such that when multiplied from the right
    % to A (i.e., A*U), the element A(i,j) is eliminated using the pivot
    % element A(i,j-1).
    %
    
    [~, m] = size(A);
    
    
    % Compute the multiplier for elimination.
    multiplier = A(i,j) / A(i,j-1);
    
    % Construct the elementary column elimination matrix U.
    % U is an identity matrix with a nonzero off-diagonal in the (j-1,j) position.
    U = eye(m);
    U(j-1,j) = -multiplier;
    
    A_new=A*U;
    end
    
    
    function E = eliminator_2x2(v, i, j)
    % Build identity
    E = eye(2);
    
    % Compute multiplier
    alpha = -v(j) / v(i);
    
    % Insert 2x2 block (upper triangular!)
    E(1,2) = alpha;
    end
    
    
    function E = eliminator_2x2L(v, i, j)
    % Build identity
    
    E = eye(2);
    
    % Compute multiplier
    alpha = -v(j) / v(i);
    
    % Insert 2x2 block
    E(2,1) = alpha;
    end
    
    
    
    function [L, A] = eliminate_element(A, i, j)%Make the elemnt i , j of A zero using L
    [m, n] = size(A);
    
    
    L = eye(m);  % Start with the identity matrix
    
    k = i - 1;  % The row above the target element
    
    
    factor = A(i, j) / A(k, j); % Compute the elimination factor
    L(i, k) = -factor; % Store in L
    
    A = L * A; % Apply the transformation
    end

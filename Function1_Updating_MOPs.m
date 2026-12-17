    function [WU,VU,HU,D_v,D_w,W1,W2,v1]=Function1_Updating_MOPs(z,w1,w2,v)
    
    %This function gets the set of nodes, the first vector of V, and two sets of weights w1 and w2
    
    %the algorithm is started from the basic solution $H_{2}$ and $V_{2}, W_{2}$, and the full procedure is applied to compute the recurrence matrix and the bi-orthonormal pairs for the problem of size $N \times N$.
    
    %Output:  The updated matrices WU, VU, and HU
    %The exact first two columns of W (W1 and W2), and the exact first column of V (v1)
    % The scaling matrices D_v and D_w computed at the end of the algorithm
    
    N=length(z);
    %%%%%%%%%%%%%%%%%%%%%First we solve a problem of size 2 by 2 as the initial solution by core transformation method
    %%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%First we compute the first and second column of W but for problem of size 2 by 2 using the results in Walter paper
    
    d1=0;%sum of the elemnt of the first weight vectors
    for i=1:2
        d1=d1+w1(i,1);
    end
    a=1/v(1,1)*1/d1;
    W1=a*w1(1:2,1);%First column of W
    v1=v(1:2,1);
    
    
    
    d2=0;%sum of the elements of the second weight vector
    for i=1:2
        d2=d2+w2(i,1);
    end
    
    
    sum1=0;
    for i=1:2
        sum1=sum1+z(i)*w1(i,1);
    end
    
    
    %w=rand;
    D22=0;
    for i=1:2
        D22=D22+z(i)*w2(i,1)-(sum1/d1)*w2(i,1);
    end
    %D22=w*D22;
    
    c=1/v1(1,1)*1/D22;
    b=-v1(1,1)*d2*c*(a);
    %Second column of W
    W2=w1(1:2,1)*b+w2(1:2,1)*c;
    
    ZU=diag([z(1);z(2)]);
    %%%%%%%%%%%%%
    A=[W2 W1];
    [L11, A1] = eliminate_element(A, 2, 2);
    v2 = L11'\v1(1:2,1);
    
    VT1I = L11'\eye(size(L11));
    WT1I = L11;
    WT1 = WT1I\eye(size(WT1I));
    VT1 = VT1I\eye(size(VT1I));
    
    W = WT1;
    V = VT1;
    
    Z = W'*ZU*V;
    
    %%%% Make the first element of W1 one
    S2 = eye(2);
    S2(1,1) = 1/A1(1,2);
    A2 = S2*A1;
    v2 = S2'\v2;
    
    VT2I = S2'\eye(size(S2));
    WT2I = S2;
    WT2 = WT2I\eye(size(WT2I));
    VT2 = VT2I\eye(size(VT2I));
    
    Z = WT2'*Z*VT2;
    
    W = W*WT2;
    V = V*VT2;
    
    %%% Make the first element of W2 zero and the second element of v
    [U, A3] = eliminate_elementUpper(A2, 1, 1); % make zero in W2 and v
    v2 = U'\v2;
    
    VT3I = U'\eye(size(U));
    WT3I = U;
    WT3 = WT3I\eye(size(WT3I));
    VT3 = VT3I\eye(size(VT3I));
    
    Z = WT3'*Z*VT3;
    
    W = W*WT3;
    V = V*VT3;
    
    %%%% Make the second element of W2 one
    S1 = eye(2);
    S1(2,2) = 1/A3(2,1); % normalization of W2
    A4 = S1*A3;
    v2 = S1'\v2;
    
    VT4I = S1'\eye(size(S1));
    WT4I = S1;
    WT4 = WT4I\eye(size(WT4I));
    VT4 = VT4I\eye(size(VT4I));
    
    HU=WT4'*Z*VT4;
    
    WU=W*WT4;
    VU=V*VT4;
    %Scaling of the vectors of W and V
    D_w=eye(2,2);
    D_v=eye(2,2);
    for k=1:2
        beta=sqrt(norm(WU(:,k),2)/norm(VU(:,k),2));
        D_w(k,k)=1/beta;
        D_v(k,k)=beta;
    end
    WU=WU*D_w';
    VU=VU*D_v;
    HU=D_w*HU*D_v;
    
    %Now we start the Updating procedure, the main loop from the smalest size 3 by 3
    for i=3:N
        ZU=blkdiag(ZU,z(i));
        HU=blkdiag(HU,z(i));
        WU=blkdiag(WU,1);
        VU=blkdiag(VU,1);
        %%%Computing the first column of WU and the second column of WU
    
    
        d1=0;%sum of the elemnt of the first weight vectors
        for k=1:i
            d1=d1+w1(k,1);
        end
        at=1/v(1,1)*1/d1;
    
        W1=at*w1(1:i,1);%First column should be equal to this
    
        v1=v(1:i,1);
    
    
        d2=0;%sum of the elements of the second weight vector
        for k=1:i
            d2=d2+w2(k,1);
        end
    
        sum1=0;
        for k=1:i
            sum1=sum1+z(k)*w1(k,1);
        end
    
        % w=rand;
        D22=0;
        for k=1:i
            D22=D22+z(k)*w2(k,1)-(sum1/d1)*w2(k,1);
        end
        %D22=w*D22;
    
    
        ct=1/v(1,1)*1/D22;
        bt=-v(1,1)*d2*ct*(at);
        %Second column of W
        W2=w1(1:i,1)*bt+w2(1:i,1)*ct;
    
    
    
        %Three 2 by 2 matrices to modify the first and the second column of W and the first column of V
        R=[1/D_w(1,1) -1/D_w(1,1)*v(1,1);0 1];
        L=[1 0;at*w1(i,1) 1];
        L1=[((bt*w1(1,1)+ct*w2(1,1))+((bt*w1(i,1)+ct*w2(i,1))*(1/D_w(1,1)*WU(1,1)*v(1,1))))/WU(1,2) 0;bt*w1(i,1)+ct*w2(i,1) 1];
    
    
    
    
        VU(:,[1,i])=((VU(:,[1,i]) / R') / L');
        VU(:,[2,i])=VU(:,[2,i]) / L1';
    
        WU(:,[1,i]) = WU(:,[1,i]) * R*L;
        WU(:,[2,i]) = WU(:,[2,i]) * L1;
    
    
        HU(:,[1,i])=((HU(:,[1,i]) / R') / L') ;
        HU(:,[2,i])=HU(:,[2,i]) / L1';
        HU([1,i],:)=L'*R'*HU([1,i],:);
        HU([2,i],:)=L1'*HU([2,i],:);
    
        for j=1:i-2%Removing the bulges
    
            if j == 1
    
                [LB, HU] = eliminate_elementU(HU, i, j);%Remove the bulge from the lower part(last row)
                HU(:,[j+1,i])=HU(:,[j+1,i])/LB;
    
                WU(:,[j+1,i])=WU(:,[j+1,i])*LB';
                VU(:,[j+1,i])=VU(:,[j+1,i])/LB;
            else
    
                [LB, HU] = eliminate_elementU(HU, i, j);%Remove the bulge from the lower part (last row)
                HU(:,[j+1,i])=HU(:,[j+1,i])/LB;
    
                WU(:,[j+1,i])=WU(:,[j+1,i])*LB';
                VU(:,[j+1,i])=VU(:,[j+1,i])/LB;
    
    
                [UB, HU] = compute_elimination_matrix_with_prev_pivotU(HU, j-1, i);%Remove the bulge from the upper part(last column)
                HU([j+1,i],:)=UB\HU([j+1,i],:);
    
                WU(:,[j+1,i])=WU(:,[j+1,i])/UB';
                VU(:,[j+1,i])=VU(:,[j+1,i])*UB;
    
            end
    
        end
    
        %%%%%Scaling
    
    
        D_w=eye(i,i);
        D_v=eye(i,i);
        for k=1:i
            beta=sqrt(norm(WU(:,k),2)/norm(VU(:,k),2));
            D_w(k,k)=1/beta;
            D_v(k,k)=beta;
        end
    
        WU=WU*D_w';
        VU=VU*D_v;
        HU=D_w*HU*D_v;
    
    end
    
    
    end
    
    
    %Functions
    
    function [U ,A]= compute_elimination_matrix_with_prev_pivotU(A, i, j)
    
    multiplier = A(i,j) / A(i,i+2);
    
    U = eye(2);
    U(1,2) = -multiplier;
    A(:,[i+2,j]) = A(:,[i+2,j])*U;
    end
    
    
    
    function [L, A] = eliminate_element(A, i, j)%Make the elemnt i , j of A zero using L
    
    L = eye(2);  % Start with the identity matrix
    
    k = i - 1;  % The row above the target element
    
    
    factor = A(i, j) / A(k, j); % Compute the elimination factor
    L(2,1) = -factor; % Store in L
    
    A([k,i],:) = L * A([k,i],:); % Apply the transformation
    end
    
    
    function [L, A] = eliminate_elementU(A, i, j)%Make the elemnt i , j of A zero using L
    
    L = eye(2);  % Start with the identity matrix
    
    
    k =j+1;  % The row above the target element
    
    
    factor = A(i, j) / A(k, j); % Compute the elimination factor
    L(2,1) = -factor; % Store in L
    
    A([k,i],:) = L * A([k,i],:); % Apply the transformation
    end
    
    
    function [U, A] = eliminate_elementUpper(A, i, j)%Make the elemnt i , j of A zero using L
    [m, n] = size(A);
    
    
    U = eye(m);  % Start with the identity matrix
    
    k = i + 1;  % The row above the target element
    
    
    factor = A(i, j) / A(k, j); % Compute the elimination factor
    U(i, k) = -factor; % Store in L
    
    A = U * A; % Apply the transformation
    end

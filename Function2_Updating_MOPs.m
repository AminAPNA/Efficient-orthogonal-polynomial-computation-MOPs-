    function [WU,VU,HU,D_v,D_w,W1,W2,v1]=Function2_Updating_MOPs(z,w1,w2,v,WU,VU,HU,D_w)
    
    %This function just does one step of updating procedure. It means that it
    %gets a solution of size N by N, and it computes the solution of size N+1 by N+1
    
    
    %Output:  The updated matrices WU, VU, and HU
    %The exact first two columns of W (W1 and W2), and the exact first column of V (v1)
    % The scaling matrices D_v and D_w computed at the end of the algorithm
    
    
    N=length(z);
    
    
    HU=blkdiag(HU,z(N));
    WU=blkdiag(WU,1);
    VU=blkdiag(VU,1);
    %%%Computing the first column of WU and the second column of WU
    
    d1=0;%sum of the elemnt of the first weight vectors
    for k=1:N
        d1=d1+w1(k,1);
    end
    at=1/v(1,1)*1/d1;
    
    W1=at*w1(1:N,1);%First column should be equal to this
    
    v1=v(1:N,1);
    
    
    d2=0;%sum of the elements of the second weight vector
    for k=1:N
        d2=d2+w2(k,1);
    end
    
    sum1=0;
    for k=1:N
        sum1=sum1+z(k)*w1(k,1);
    end
    
    % w=rand;
    D22=0;
    for k=1:N
        D22=D22+z(k)*w2(k,1)-(sum1/d1)*w2(k,1);
    end
    %D22=w*D22;
    
    
    ct=1/v(1,1)*1/D22;
    bt=-v(1,1)*d2*ct*(at);
    %Second column of W
    W2=w1(1:N,1)*bt+w2(1:N,1)*ct;
    
    
    %Three 2 by 2 matrices to modify the first and the second column of W and the first column of V
    R=[1/D_w(1,1) -1/D_w(1,1)*v(1,1);0 1];
    L=[1 0;at*w1(N,1) 1];
    L1=[((bt*w1(1,1)+ct*w2(1,1))+((bt*w1(N,1)+ct*w2(N,1))*(1/D_w(1,1)*WU(1,1)*v(1,1))))/WU(1,2) 0;bt*w1(N,1)+ct*w2(N,1) 1];
    
    
    
    VU(:,[1,N])=((VU(:,[1,N]) / R') / L');
    VU(:,[2,N])=VU(:,[2,N]) / L1';
    
    WU(:,[1,N]) = WU(:,[1,N]) * R*L;
    WU(:,[2,N]) = WU(:,[2,N]) * L1;
    
    
    HU(:,[1,N])=((HU(:,[1,N]) / R') / L') ;
    HU(:,[2,N])=HU(:,[2,N]) / L1';
    HU([1,N],:)=L'*R'*HU([1,N],:);
    HU([2,N],:)=L1'*HU([2,N],:);
    
    for j=1:N-2%Removing the bulges
    
        if j == 1
    
            [LB, HU] = eliminate_elementU(HU, N, j);%Remove the bulge from the lower part(last row)
            HU(:,[j+1,N])=HU(:,[j+1,N])/LB;
    
            WU(:,[j+1,N])=WU(:,[j+1,N])*LB';
            VU(:,[j+1,N])=VU(:,[j+1,N])/LB;
        else
    
            [LB, HU] = eliminate_elementU(HU, N, j);%Remove the bulge from the lower part (last row)
            HU(:,[j+1,N])=HU(:,[j+1,N])/LB;
    
            WU(:,[j+1,N])=WU(:,[j+1,N])*LB';
            VU(:,[j+1,N])=VU(:,[j+1,N])/LB;
    
    
            [UB, HU] = compute_elimination_matrix_with_prev_pivotU(HU, j-1, N);%Remove the bulge from the upper part(last column)
            HU([j+1,N],:)=UB\HU([j+1,N],:);
    
            WU(:,[j+1,N])=WU(:,[j+1,N])/UB';
            VU(:,[j+1,N])=VU(:,[j+1,N])*UB;
    
        end
    
    end
    
    D_w=zeros(N,N);
    D_v=zeros(N,N);
    for k=1:N
        beta=sqrt(norm(WU(:,k),2)/norm(VU(:,k),2));
        D_w(k,k)=1/beta;
        D_v(k,k)=beta;
    end
    WU=WU*D_w';
    VU=VU*D_v;
    HU=D_w*HU*D_v;
    
    
    end
    
    
    
    %Functions
    function [U ,A]= compute_elimination_matrix_with_prev_pivotU(A, i, j)
    
    multiplier = A(i,j) / A(i,i+2);
    
    U = eye(2);
    U(1,2) = -multiplier;
    A(:,[i+2,j]) = A(:,[i+2,j])*U;
    end
    
    
    
    
    
    function [L, A] = eliminate_elementU(A, i, j)%Make the elemnt i , j of A zero using L
    
    L = eye(2);  % Start with the identity matrix
    
    
    k =j+1;  % The row above the target element
    
    
    factor = A(i, j) / A(k, j); % Compute the elimination factor
    L(2,1) = -factor; % Store in L
    
    A([k,i],:) = L * A([k,i],:); % Apply the transformation
    end


    function [W,V]=Function_Computing_WV(z,W1,W2,v1,HU)
    % This function takes the recurrence matrix, either in numerical or exact form, and computes the biorthogonal pair W and V using the recurrence relations of multiple orthogonal polynomials (MOPs).
    
    N=length(z);
    W=zeros(N,N);
    V=zeros(N,N);
    V(:,1)=v1;
    W(:,1)=W1;
    W(:,2)=W2;
    Z=diag(z(1:N));
    H=HU;
    
    for k = 1:N-1
    
        rhs = Z*V(:,k);
    
        if k >= 1
            rhs = rhs - H(k,k)*V(:,k);
        end
    
        if k >= 2
            rhs = rhs - H(k-1,k)*V(:,k-1);
        end
    
        if k >= 3
            rhs = rhs - H(k-2,k)*V(:,k-2);
        end
    
        V(:,k+1) = rhs / H(k+1,k);
    
    end
    
    
    for k = 1:N-2
    
        rhs = Z* W(:,k) ...
            - H(k,k)   * W(:,k) ...
            - H(k,k+1) * W(:,k+1);
    
        if k > 1
            rhs = rhs - H(k,k-1) * W(:,k-1);
        end
    
        W(:,k+2) = rhs / H(k,k+2);
    
    end
    end

    function [w1,w2] = hahn_data(N,alpha1,alpha2,beta)
    
    % inner product weights
    w1 = zeros(N,1);
    w2 = zeros(N,1);
    for k = 1:(N)
        w1(k) = (pochhammer(alpha1+1,k-1)/factorial(k-1))*(pochhammer(beta+1,(N-1)-k+1)/factorial((N-1)-k+1));
        w2(k) = (pochhammer(alpha2+1,k-1)/factorial(k-1))*(pochhammer(beta+1,(N-1)-k+1)/factorial((N-1)-k+1));
    end
    
    end
    
    
    function result = pochhammer(x, k)
    % Computes the Pochhammer symbol (x)_k
    result = prod(x:(x + k - 1));
    if k == 0
        result = 1; % By definition (x)_0 = 1
    end
    end

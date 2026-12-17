    function H = hahn_exact(N,alpha1,alpha2,beta)
    %% Recursion Matrix (Arvesu, Coussement, Van Assche; 2003)
    H = zeros(N+1,N+1);
    %We need to compute b,c,d and set them into the matrix H
    %In order to compute b,c,d, first we need to compute A,B,C,D
        function result = A(n1, n2, alpha1, alpha2, beta, N)
            result = (n1 * (n1 + n2 + beta + alpha2) * (n1 + n2 + beta) * (beta + n1 + alpha1 + 1 + N)) / ...
                ((n1 + 2*n2 + beta + alpha2) * (2*n1 + n2 + beta + alpha1) * (2*n1 + n2 + beta + alpha1 + 1));
        end
    
        function result = B(n1, n2, alpha1, alpha2, beta, N)
            numerator = (n1 + alpha1 - alpha2) * (n1 + n2 + beta + alpha1) * (n1 + n2 + beta - 1) * (N - n1 - n2 + 1);
            denominator = (n1 + 2*n2 + beta + alpha2 - 1) * (2*n1 + n2 + beta + alpha1) * (2*n1 + n2 + beta + alpha1 - 1);
            result = numerator / denominator;
        end
    
        function result = C(n1, n2, alpha1, alpha2, beta, N)
            numerator = (n1 + alpha1) * (n1 + n2 + beta + alpha1 - 1) * (n1 + n2 + beta + alpha2 - 1) * (N - n1 - n2 + 2);
            denominator = (n1 + 2*n2 + beta + alpha2 - 2) * (2*n1 + n2 + beta + alpha1 - 2) * (2*n1 + n2 + beta + alpha1 - 1);
            result = numerator / denominator;
        end
    
        function result = D(n1, n2, alpha1, alpha2, beta)
            numerator = (beta + n1 + n2) * n1 * n2;
            denominator = (2*n1 + n2 + alpha1 + beta + 1) * (n1 + 2*n2 + alpha2 + beta);
            result = numerator / denominator;
        end
    
        function res = b(k,alpha1,alpha2,beta,N)%k is the number of culomn of H
            if (mod(k,2) == 0)
                n = k/2 - 1;%n is the multi index value, in the even columns we have (n+1,n)
                res =  A(n,n+1,alpha2,alpha1,beta,N) + A(n+1,n,alpha1,alpha2+1,beta,N) + D(n,n+1,alpha2,alpha1,beta) + C(n+1,n+2,alpha2,alpha1, beta, N); %(n+1,n+1) recursion
            else
                n = fix(k/2);%in the odd columns we have (n,n)
                res = A(n,n,alpha1,alpha2,beta,N) + A(n,n,alpha2,alpha1+1,beta,N) + D(n,n,alpha1,alpha2,beta) + C(n+1,n+1,alpha1,alpha2,beta,N); % (n+1,n) recursion
            end
    
        end
    
        function res = c(k,alpha1,alpha2,beta,N)%k is the number of culomn of H
            if (mod(k,2) == 0)
                n = k/2 - 1;%n is the multi index value, in the even columns we have (n+1,n)
                res = (A(n,n+1,alpha2,alpha1,beta,N)+A(n+1,n,alpha1,alpha2+1,beta,N)+D(n,n+1,alpha2,alpha1,beta))*C(n+1,n+1,alpha1,alpha2,beta,N)+ A(n,n+1,alpha2,alpha1,beta,N)*B(n,n+1,alpha2,alpha1,beta,N); %(n+1,n+1) recursion
            else
                n = fix(k/2);%in the odd columns we have (n,n)
                res = (A(n,n,alpha1,alpha2,beta,N)+A(n,n,alpha2,alpha1+1,beta,N)+D(n,n,alpha1,alpha2,beta))*C(n,n+1,alpha2,alpha1,beta,N)+ (A(n,n,alpha1,alpha2,beta,N)*B(n,n,alpha1,alpha2,beta,N));%(n+1,n) recursion
            end
        end
    
        function res = d(k,alpha1,alpha2,beta,N)
            if (mod(k,2) == 0)
                n = k/2 - 1;
                res = A(n,n+1,alpha2,alpha1,beta,N)*B(n,n+1,alpha2,alpha1,beta,N)*C(n,n+1,alpha2,alpha1,beta,N); %(n+1,n+1) recursion
            else
                n = fix(k/2);
                res = A(n,n,alpha1,alpha2,beta,N)*B(n,n,alpha1,alpha2,beta,N)*C(n,n,alpha1,alpha2,beta,N); %(n+1,n) recursion
            end
        end
    
    % Fill matrix H_N
    for k = 1:N+1
        H(k, k) = b(k,alpha1,alpha2,beta,N); % Diagonal elements (b_k)
        if k < N+1
            H(k+1, k) = 1; % Below diagonal elements (1s)
        end
    
        if k > 1
            H(k-1, k) = c(k,alpha1,alpha2,beta,N); % Superdiagonal elements (c_k)
        end
    
        if k > 2
            H(k-2, k) = d(k,alpha1,alpha2,beta,N); % Two below diagonal elements (d_k)
        end
    end
    
    end

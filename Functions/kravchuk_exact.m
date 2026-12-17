    function H = kravchuk_exact(N,p1,p2)
    %% Recursion Matrix (Arvesu, Coussement, Van Assche; 2003)
    H = zeros(N+1,N+1);
    
        function res = b(k)
            if (mod(k,2) == 0)
                n = k/2 - 1;
                res = -(n)*(2*p2-1) - (n+1)*(p1+p2-1) + p2*N; %(n+1,n+1) recursion
            else
                n = fix(k/2);
                res = -n*(2*p1-1) - n*(p1+p2-1) + p1*N; % (n+1,n) recursion
            end
        end
    
        function res = c(k)
            if (mod(k,2) == 0)
                n = k/2 - 1;
                res = ((n)*(p2^2 - p2) + (n+1)*(p1^2 - p1)) * (2*n + 1 - N - 1); %(n+1,n+1) recursion
            else
                n = fix(k/2);
                res = ((n)*(p1^2 - p1) + n*(p2^2 - p2)) * (2*n - N - 1); %(n+1,n) recursion
            end
        end
    
        function res = d(k)
            if (mod(k,2) == 0)
                n = k/2 - 1;
                res = (2*n + 1 - N - 1) * (2*n + 1 - N - 2) * (1-p2) * (p2-p1) * p2 * (n);%(n+1,n+1) recursion
            else
                n = fix(k/2);
                res = (2*n - N - 1) * (2*n - N - 2) * (1-p1) * (p1-p2) * p1 * n;%(n+1,n) recursion
            end
        end
    
    % Fill matrix H_N
    for k = 1:N+1
        H(k, k) = b(k); % Diagonal elements (b_k)
        if k < N+1
            H(k+1, k) = 1; % Below diagonal elements (1s)
        end
    
        if k > 1
            H(k-1, k) = c(k); % Superdiagonal elements (c_k)
        end
    
        if k > 2
            H(k-2, k) = d(k); % Two below diagonal elements (d_k)
        end
    end
    
    end

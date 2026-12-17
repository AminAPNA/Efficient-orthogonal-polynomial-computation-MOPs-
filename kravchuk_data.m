    function [w1,w2] = kravchuk_data(N,p1,p2)
    
    % inner product weights
    w1 = zeros(N,1);
    w2 = zeros(N,1);
    for k = 1:(N)
        w1(k) = nchoosek(N-1, k-1) * (p1^(k-1)) * ((1 - p1)^((N-1)-(k-1)));
        w2(k) = nchoosek(N-1, k-1) * (p2^(k-1)) * ((1 - p2)^((N-1)-(k-1)));
    end
    
    end

    clearvars;
    max_degree = 100;
    nRuns = 5;
    
    errR_all = zeros(max_degree-1, nRuns);
    errO_all = zeros(max_degree-1, nRuns);
    
    
    for run = 1:nRuns
    
        % --- random initialization for each run ---
        errR = zeros(max_degree-1,1);%Error of the recurence relation
        errO = zeros(max_degree-1,1);%Error of the biorthogonality
    
        [z1] = jacpts(max_degree,-.5,-.5);
    
        v = zeros(max_degree,1);
        v(:,1) = rand;%The first vector of V
    
        w1 = rand(max_degree,1);%The weight vectors
        w2 = rand(max_degree,1);
    
        for M = 2:max_degree
    
            z = z1(1:M);
    
            if M == 2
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
                %%%%%%%%%%%%%We put the first column of W and the second column of W in A
    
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
    
            else
                [WU,VU,HU,D_v,D_w,W1,W2,v1] = Function2_Updating_MOPs(z,w1,w2,v,WU,VU,HU,D_w);
    
            end
    
    
            errR(M-1) = norm(WU'*diag(z)*VU - HU, 2)/max(norm(WU'*diag(z)*VU,2),norm(HU,2));
            errO(M-1) = norm(WU'*VU - eye(M), 2);
    
    
        end
    
        % --- store results ---
        errR_all(:,run) = errR;
        errO_all(:,run) = errO;
    
    end
    
    
    
    errR_mean = mean(errR_all, 2);
    errO_mean = mean(errO_all, 2);
    
    
    %Figure of errors
    x1 = 2:max_degree;
    x2 = 2:50;
    
    h = semilogy(x1, errR_mean, 'b-*', ...
        x1, errO_mean, 'r-o');
    
    set(h(1), 'MarkerFaceColor','b')
    
    
    xlabel('$N$','Interpreter','latex');
    legend({'$ E_r (scaled)$', ...
        '$E_{bo} (scaled)$'}, ...
        'Interpreter','latex', ...
        'Location','southeast');
    
    saveas(gcf, 'exm3.png');
    matlab2tikz('filename', 'exm3.tex', 'showInfo', false, 'width', '7cm', 'height', '6cm', 'extraAxisOptions', {'grid=major', 'ticklabel style={font=\small}', 'label style={font=\small}', 'legend style={font=\scriptsize}'})
    
    
    
    % Functions
    function [L, A] = eliminate_element(A, i, j)%Make the elemnt i , j of A zero using L
    
    L = eye(2);  % Start with the identity matrix
    
    k = i - 1;  % The row above the target element
    
    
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

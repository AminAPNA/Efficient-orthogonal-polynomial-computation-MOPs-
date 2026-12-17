    clearvars;
    
    N = 40;
    [z1] = linspace(-1,1,N).';
    
    num_trials = 5;
    
    
    num_cycles = 20;   % number of remove/add repetitions
    
    errH_all = zeros(2*num_cycles,num_trials);
    errI_all = zeros(2*num_cycles,num_trials);
    size_vec = zeros(2*num_cycles,1);
    step_type = strings(2*num_cycles,1);
    
    for trial = 1:num_trials
    
        fprintf('\nRandom set %d of %d\n', trial, num_trials);
    
        v = rand(N,1);%The first vector of V
        w1 = rand(N,1);%The weight vectors
        w2 = rand(N,1);
    
        %%% Build updating solution up to N = 40
        for M = 2:N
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
    
                A = [W2 W1];
    
                [L11, A1] = eliminate_element(A, 2, 2);
                v2 = L11'\v1;
    
                WT1 = L11\eye(size(L11));
                VT1 = L11';
    
                W = WT1;
                V = VT1;
    
                Z = W'*ZU*V;
    
                S2 = eye(2);
                S2(1,1) = 1/A1(1,2);
                A2 = S2*A1;
                v2 = S2'\v2;
    
                WT2 = S2\eye(size(S2));
                VT2 = S2';
    
                Z = WT2'*Z*VT2;
    
                W = W*WT2;
                V = V*VT2;
    
                [U, A3] = eliminate_elementUpper(A2, 1, 1);
                v2 = U'\v2;
    
                WT3 = U\eye(size(U));
                VT3 = U';
    
                Z = WT3'*Z*VT3;
    
                W = W*WT3;
                V = V*VT3;
    
                S1 = eye(2);
                S1(2,2) = 1/A3(2,1);
                A4 = S1*A3;
                v2 = S1'\v2;
    
                WT4 = S1\eye(size(S1));
                VT4 = S1';
    
                HU = WT4'*Z*VT4;
    
                WU = W*WT4;
                VU = V*VT4;
    
                D_w = eye(2,2);
                D_v = eye(2,2);
    
                for k = 1:2
                    beta = sqrt(norm(WU(:,k),2)/norm(VU(:,k),2));
                    D_w(k,k) = 1/beta;
                    D_v(k,k) = beta;
                end
    
                WU = WU*D_w';
                VU = VU*D_v;
                HU = D_w*HU*D_v;
    
            else
                [WU,VU,HU,D_v,D_w,W1,W2,v1] = ...
                    Function2_Updating_MOPs(z,w1,w2,v,WU,VU,HU,D_w);%Computing the solution of size N by N
            end
        end
    
        %%% Alternate: remove last node, then add it back
        Vcur = VU;
        Wcur = WU;
        Hcur = HU;
        zcur = z1(1:N);
    
        for cycle = 1:num_cycles
    
            % ---------- Downdate: N -> N-1 ----------
            [Vcur, Wcur, Hcur] = Downdating_Function(zcur, Vcur, Wcur, Hcur);
    
            zcur = zcur(1:end-1);
            ncur = length(zcur);
    
            k = 2*cycle - 1;
            step_type(k) = "downdate";
            size_vec(k) = ncur;
    
            errH_all(k,trial) = norm(Wcur' * diag(zcur) * Vcur - Hcur, 2) / ...
                max(norm(Wcur' * diag(zcur) * Vcur, 2), norm(Hcur, 2));
    
            errI_all(k,trial) = norm(Wcur' * Vcur - eye(ncur), 2);
    
            % D_w may be needed by your updating routine
            D_w = eye(ncur);
    
            % ---------- Update: N-1 -> N ----------
            zcur = z1(1:N);
    
            [Wcur,Vcur,Hcur,D_v,D_w,W1,W2,v1] = ...
                Function2_Updating_MOPs(zcur,w1,w2,v,Wcur,Vcur,Hcur,D_w);
    
            ncur = length(zcur);
    
            k = 2*cycle;
            step_type(k) = "update";
            size_vec(k) = ncur;
    
            errH_all(k,trial) = norm(Wcur' * diag(zcur) * Vcur - Hcur, 2) / ...
                max(norm(Wcur' * diag(zcur) * Vcur, 2), norm(Hcur, 2));
    
            errI_all(k,trial) = norm(Wcur' * Vcur - eye(ncur), 2);
    
        end
    end
    
    %%% Average over random choices
    errH_avg = mean(errH_all,2);
    errI_avg = mean(errI_all,2);
    
    fprintf('\nAverage alternating down/update errors over %d random sets:\n', num_trials);
    for k = 1:2*num_cycles
        fprintf('Step %2d: %-8s size = %2d, avg err_H = %.3e, avg err_I = %.3e\n', ...
            k, step_type(k), size_vec(k), errH_avg(k), errI_avg(k));
    end
    
    %%% Plot
    figure;
    
    steps = 1:2*num_cycles;
    
    idx_down = 1:2:2*num_cycles;
    idx_up   = 2:2:2*num_cycles;
    
    semilogy(steps, errH_avg, 'b-');
    hold on;
    semilogy(steps, errI_avg, 'r-');
    
    semilogy(idx_down, errH_avg(idx_down), 'b*');
    semilogy(idx_up,   errH_avg(idx_up),   'bo');
    
    semilogy(idx_down, errI_avg(idx_down), 'r*');
    semilogy(idx_up,   errI_avg(idx_up),   'ro');
    
    grid on;
    box on;
    
    xlabel('Step','Interpreter','latex');
    
    legend({'$E_r (new)$', '$E_{bo} (new)$'}, ...
        'Interpreter','latex', ...
        'Location','northwest');
    
    xlim([1 2*num_cycles]);
    
    saveas(gcf, 'alternating_down_update2.png');
    
    matlab2tikz('filename', 'alternating_down_update2.tex', ...
        'showInfo', false, ...
        'width', '7cm', ...
        'height', '6cm', ...
        'extraAxisOptions', {'grid=major', ...
        'ticklabel style={font=\small}', ...
        'label style={font=\small}', ...
        'legend style={font=\scriptsize}'});
    
    % Functions
    
    function [L, A] = eliminate_element(A, i, j)%Make the elemnt i , j of A zero using L
    [m, n] = size(A);
    
    
    L = eye(m);  % Start with the identity matrix
    
    k = i - 1;  % The row above the target element
    
    
    factor = A(i, j) / A(k, j); % Compute the elimination factor
    L(i, k) = -factor; % Store in L
    
    A = L * A; % Apply the transformation
    end
    
    
    function [U, A] = eliminate_elementUpper(A, i, j)%Make the elemnt i , j of A zero using L
    [m, n] = size(A);
    
    
    U = eye(m);  % Start with the identity matrix
    
    k = i + 1;  % The row above the target element
    
    
    factor = A(i, j) / A(k, j); % Compute the elimination factor
    U(i, k) = -factor; % Store in L
    
    A = U * A; % Apply the transformation
    end
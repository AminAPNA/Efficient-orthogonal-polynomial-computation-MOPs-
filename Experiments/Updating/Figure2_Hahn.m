    clearvars;
    max_degree = 100;
    errR = zeros(max_degree-1,1);%Error vector of the recurrence relation
    errO = zeros(max_degree-1,1);%Error vector of the biorthonormality
    
    errR1 = zeros(max_degree-1,1);%Error vector of the recurrence relation for the old scaling case
    errO1 = zeros(max_degree-1,1);%Error vector of the biorthonormality for the old scaling case 
    
    % Hahn PARAMETERS
    beta1 = 1;
    beta2 = 1.5;
    gamma = 1;
    
    for M = 2:max_degree
    
        [w1,w2] = hahn_data(M,beta1,beta2,gamma);%The weight vectors
        z=(0:M-1).';%nodes
    
    
        v=ones(M,1);%The first vector of V
    
    
    
        [WU,VU,HU,D_v,D_w,W1,W2,v1]=Function1_Updating_MOPs(z,w1,w2,v);%Updating with a new scaling strategy
        [WU1,VU1,HU1]=Function1_Updating_MOPs_Without_Scaling(z,w1,w2,v);%Updating with the old scaling strategy
    
    
    
        errR(M-1) = norm(WU'*diag(z)*VU-HU,2)/max(norm(WU'*diag(z)*VU,2),norm(HU,2));%Error of the recurrence relation
        errO(M-1) = norm(WU'*VU-eye(M),2);%Error of the biorthonormality
    
    
        errR1(M-1) = norm(WU1'*diag(z)*VU1-HU1,2)/max(norm(WU1'*diag(z)*VU1,2),norm(HU1,2));%Error of the recurrence relation
        errO1(M-1) = norm(WU1'*VU1-eye(M),2);%Error of the biorthonormality
    
    end
    
    %%%%The figure of the errors
        x1 = 2:max_degree;
        x2 = 2:25;
    
        h = semilogy(x1, errR,  'b-*', ...
            x1, errO,  'r-o', ...
            x2, errR1(1:length(x2)), 'b-s', ...
            x2, errO1(1:length(x2)), 'r-^');
    
    
        set(h(1), 'MarkerFaceColor','b')
        set(h(3), 'MarkerFaceColor','b')
    
    
        xlabel('$N$','Interpreter','Latex');
        ylabel('','Interpreter','Latex');
        legend({'$E_r$ (new)', ...
            '$E_{bo}$ (new)', ...
            '$E_r$ (old)', ...
            '$E_{bo}$ (old)'}, ...
            'Interpreter','latex', ...
            'Location','southeast');
        saveas(gcf, 'exm2.png');
    matlab2tikz('filename', 'exm2.tex', 'showInfo', false, 'width', '7cm', 'height', '6cm', 'extraAxisOptions', {'grid=major', 'ticklabel style={font=\small}', 'label style={font=\small}', 'legend style={font=\scriptsize}'})
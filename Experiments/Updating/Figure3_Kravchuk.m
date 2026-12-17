    clearvars;
    max_degree = 25;
    
    errOE = zeros(max_degree-1,1);%Error vector of the biorthogonality using the numerical computed H
    errOE1 = zeros(max_degree-1,1);%Error vector of the biorthogonality using exact H
    
    
    % Hahn PARAMETERS
    p1 = 0.4;
    p2 = 0.5;
    
    
    for M = 2:max_degree
    
        [w1,w2] = kravchuk_data(M,p1,p2);%The weights
        H = kravchuk_exact(M-1,p1,p2);%The exact H
        z=(0:M-1).';%Nodes
    
        v=ones(M,1);%The first vector of V
    
    
        [WU,VU,HU,D_v,D_w,W1,W2,v1]=Function1_Updating_MOPs(z,w1,w2,v);
    
        [WE,VE]=Function_Computing_WV(z,W1,W2,v1,H);%Computing W and V via the numerical H
    
        v1=v1.*D_v(1,1);
        W1=W1.*D_w(1,1);
        W2=W2*D_w(2,2);
    
        [W,V]=Function_Computing_WV(z,W1,W2,v1,HU);%Comouting W and V via exact H
    
    
        errOE(M-1) = norm(W'*V - eye(M), 2);
        errOE1(M-1) = norm(WE'*VE- eye(M), 2);
    
    
    end
    
    %%%%The figure of the errors
    x1 = 2:max_degree;
    
    h = semilogy(x1, errOE(1:length(x1)), 'b-*',...
        x1, errOE1(1:length(x1)), 'r-o');
    
    set(h(1), 'MarkerFaceColor','b')
    
    xlabel('$N$','Interpreter','Latex');
    ylabel('','Interpreter','Latex');
    legend({'$E_{bo}$ ($\widetilde{H}_{N})$', ...
        '$E_{bo}$ ($H_{N}$)'}, ...
        'Interpreter','latex', ...
        'Location','southeast');
    saveas(gcf, 'exm.png');
matlab2tikz('filename', 'exm.tex', 'showInfo', false, 'width', '7cm', 'height', '6cm', 'extraAxisOptions', {'grid=major', 'ticklabel style={font=\small}', 'label style={font=\small}', 'legend style={font=\scriptsize}'})
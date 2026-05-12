%% Plots the domain of attraction enclosed by the stable manifold of the chosen parameter sets

format long;

P4 = [0.041641, 5.2893, 0.91114, 2.6006, 1.6234];
P1 = [0.048468, 5.9072, 0.75313, 3.0236, 1.5285];
P2 = [0.046942, 5.9573, 0.89222, 2.7743, 1.6965];
P3 = [0.038165, 5.4055, 0.98995, 3.1267, 1.5968];



fp1 = [0.30342,0.42223];
fp2 = [0.31533,0.30805];
fp3 = [0.34674,0.34167];
fp4 = [0.37856,0.38283];


ls= {'--', '-.', ':', '-'};
lbl = {'<24h (1) ','24-48h (2) ','48-72h (3) ','>72h (4)'};

figure;
hold on
manifold(P1, fp1, ls{1}, lbl{1});
manifold(P2, fp2, ls{2}, lbl{2});
manifold(P3, fp3, ls{3}, lbl{3});
manifold(P4, fp4, ls{4}, lbl{4});
hold off
ylim([0.2,1.0])
xlim([0.2,1.0])
legend("show",'location','best')
xlabel("$p$","Interpreter", "latex");
ylabel("$a$","Interpreter", "latex");
set(gca,'FontSize',20)

function manifold(params, FP, linestyle, label)
    F1 = @(p,a) -params(5)*p + (params(1) + params(2)*p.^2./(1+p.^2))./(1+a.^2);
    F2 = @(p,a) -a + params(4)*p.^2./(params(3).^2 + p.^2);

    ev = Jac(FP(1), FP(2), params);
    ev11 = ev(2); ev12 = ev(4); 

    tmax=1000; dt=-0.001; m=round(tmax/abs(dt));
    eps=0.001;
    pstr = FP(1); astr = FP(2);

    p = pstr+eps*ev11; a=astr+eps*ev12;
    P1=[]; A1=[];
    for i=1:m
        pp=p+dt*F1(p,a);
        aa=a+dt*F2(p,a);
        if pp >= 2 || aa >=4, break; end
        if mod(i,100)==0
            P1 = [P1, pp];
            A1 = [A1, aa];
        end
        p=pp; a=aa;
    end

    p = pstr - eps*ev11; a=astr - eps*ev12;
    P2=[]; A2=[];
    for i=1:m
        pp=p+dt*F1(p,a);
        aa=a+dt*F2(p,a);
        if pp >= 2 || aa >=4, break; end
        if mod(i,100)==0
            P2 = [P2, pp];
            A2 = [A2, aa];
        end
        p=pp; a=aa;
    end

    plot(P1,A1, 'k','LineWidth', 1.0, "LineStyle", linestyle, "DisplayName", label, 'LineWidth', 1.5);
    plot(P2,A2, 'k','LineWidth', 1.0, "LineStyle", linestyle, "HandleVisibility","off", 'LineWidth', 1.5);
end
function [EV] = Jac(pstr, astr, params)
    syms p a;
    g = params(5); a4 = params(4); a3 = params(3); a2 = params(2); a1 = params(1);  

    dpdt = -g * p + (a1 + a2 * p^2 / (1 + p^2)) / (1 + a^2);
    dadt = -a + a4 * p^2 / (a3^2 + p^2);

    % Compute Jacobian
    J1 = jacobian([dpdt, dadt], p);
    J2 = jacobian([dpdt, dadt], a);
    J1 = double(subs(J1, {p, a}, {pstr, astr}));
    J2 = double(subs(J2, {p, a}, {pstr, astr}));

    % Form matrix and compute eigenvectors
    M = [J1(1), J2(1); J1(2), J2(2)];
    [EV, ~] = eig(M);
    EV = [EV(1, 1), EV(2, 1), EV(1, 2), EV(2, 2)]';
end





% P1 = [0.048468, 5.9072, 0.75313, 3.0236, 1.5285];
% P2 = [0.046942, 5.9573, 0.89222, 2.7743, 1.6965];
% P3 = [0.038165, 5.4055, 0.98995, 3.1267, 1.5968];
% P4 = [0.041641, 5.2893, 0.91114, 2.6006, 1.6234];
% fp1 = [0.30342,0.42223]; fp2 = [0.31533,0.30805]; fp3 = [0.34674,0.34167]; fp4 = [0.37856,0.38283];

% ls= {'--', '-.', ':', '-'}; lbl = {'<24h','24-48h','48-72h','>72h'};
% for i=1:4
%     manifold(P1,fp1);
%     hold on
%     manifold(P2,fp2);
%     manifold(P3,fp3);
%     manifold(P4,fp4);
% end
% hold off
% ylim([0,2])
% xlim([0,2])
% legend('<24h','24-48h','48-72h','>72h')
% legend("show")
% xlabel("$p$","Interpreter", "latex");
% ylabel("$a$","Interpreter", "latex");
% set(gca,'FontSize',20)

% function manifold(params, FP) 

%     F1 = @(p,a) -params(5)*p + (params(1) + params(2)*p.^2./(1+p.^2))./(1+a.^2);
%     F2 = @(p,a) -a + params(4)*p.^2./(params(3).^2 + p.^2);
%     ev = Jac(FP(1), FP(2), params);
%     ev11 = ev(2); ev12 = ev(4); 
    
%     P1=[]; A1=[];
%     P2=[]; A2=[];
    
%     tmax=1000;
%     dt=-0.001;
%     m=tmax/abs(dt);
%     eps=0.001;
%     pstr = FP(1); astr = FP(2);
%     p=pstr+eps*ev11;
%     a=astr+eps*ev12;
%     P1 = [P1, p]; A1= [A1, a];
    
%        for i = 1:m
%         pp = p + dt * F1(p, a);
%         aa = a + dt * F2(p, a);
    
%         if pp >= 2 || aa >= 4
%             break;
%         end
    
%         if mod(i, 100) == 0
%             P1 = [P1, pp];
%             A1 = [A1, aa];
%         end
    
%         p = pp;
%         a = aa;
%     end
    
    
%     plot(P1,A1, 'k','LineWidth', 1.0, "LineStyle","-","HandleVisibility","off");
%     hold on
%     plot(P2,A2, 'k', 'LineWidth', 1.0, "LineStyle","-", "HandleVisibility","off");
    
    
%     p=pstr-eps*ev11;
%     a=astr-eps*ev12;
    
%     P2 = [P2, p]; A2 = [A2, a];
    
%     for i=1:m
%         pp=p+dt*F1(p,a);
%         aa=a+dt*F2(p,a);
    
%         if pp >= 2 || aa >= 4
%             break;
%         end
    
%         if mod(i,100)==0
%             P2 = [P2;pp];
%             A2 = [A2;aa];
%         end
    
%         p = pp;
%         a = aa;
%     end
%     plot(P1,A1, 'k', 'LineWidth', 1.0, "LineStyle","-", "HandleVisibility","off");
%     hold on
%     plot(P2,A2, 'k', 'LineWidth', 1.0, "LineStyle","-", "HandleVisibility","off");
%     hold off


% end


% function [EV] = Jac(pstr, astr, params)
%     syms p a;
%     g = params(5); a4 = params(4); a3 = params(3); a2 = params(2); a1 = params(1);  

%     dpdt = -g * p + (a1 + a2 * p^2 / (1 + p^2)) / (1 + a^2);
%     dadt = -a + a4 * p^2 / (a3^2 + p^2);
    
%     J1 = jacobian([dpdt, dadt], p);
%     J2 = jacobian([dpdt, dadt], a);
    
%     J1 = double(subs(J1, {p, a}, {pstr, astr}));
%     J2 = double(subs(J2, {p, a}, {pstr, astr}));
    
%     M = [J1(1), J2(1); J1(2), J2(2)];
%     [EV, ~] = eig(M);
%     EV = [EV(1, 1), EV(2, 1), EV(1, 2), EV(2, 2)]';
    
% end




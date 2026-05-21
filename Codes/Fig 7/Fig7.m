%% Create the two stable manifolds at different alpha1 values

clear; clc;

alpha1_vals = [0.04, 0.05];

a2 = 8;
a3 = 0.5;
a4 = 3.5;
g  = 1.25;
f  = 5;

colors = {'k:','k'};


P_all = cell(length(alpha1_vals),2);
A_all = cell(length(alpha1_vals),2);


for k = 1:length(alpha1_vals)

    alpha1 = alpha1_vals(k);
    params = [alpha1, a2, a3, a4, g, f];

    F1 = @(p,a) -g*p + alpha1./(1+f*a.^2) + ...
        (a2*p.^2./(1+p.^2))./(1+a.^2);

    F2 = @(p,a) -a + (a4*p.^2./(a3^2 + p.^2));

    [pstar, astar] = ode_roots([0.15,0.1],params);

    EV = eigv([pstar, astar], params);

    ev11 = EV(2);
    ev12 = EV(4);


    tmax = 10000;
    dt   = -0.001;
    eps  = 1e-4;

    P1=[]; A1=[];
    P2=[]; A2=[];

    p = pstar + eps*ev11;
    a = astar + eps*ev12;

    for i=1:tmax/abs(dt)
        pp = p + dt*F1(p,a);
        aa = a + dt*F2(p,a);

        if pp<0 || aa<0 || pp>=2 || aa>=2
            break;
        end

        P1=[P1; pp];
        A1=[A1; aa];

        p=pp; a=aa;
    end

    p = pstar - eps*ev11;
    a = astar - eps*ev12;

    for i=1:tmax/abs(dt)
        pp = p + dt*F1(p,a);
        aa = a + dt*F2(p,a);

        if pp<0 || aa<0 || pp>=2 || aa>=2
            break;
        end

        P2=[P2; pp];
        A2=[A2; aa];

        p=pp; a=aa;
    end

    P_all{k,1}=P1;
    A_all{k,1}=A1;
    P_all{k,2}=P2;
    A_all{k,2}=A2;

end


P_low  = [P_all{1,1}; flipud(P_all{1,2})];
A_low  = [A_all{1,1}; flipud(A_all{1,2})];

P_high = [P_all{2,1}; flipud(P_all{2,2})];
A_high = [A_all{2,1}; flipud(A_all{2,2})];

Px = [P_low; flipud(P_high)];
Ax = [A_low; flipud(A_high)];



figure; hold on;


patch(Px,Ax,[0.85 0.85 0.85], ...
    'EdgeColor','none', ...
    'HandleVisibility','off');

% plot curves
for k=1:length(alpha1_vals)

    label = sprintf('\\alpha_1 = %.4f',alpha1_vals(k));

    plot(P_all{k,1},A_all{k,1},colors{k}, ...
        'LineWidth',2,'DisplayName',label);

    plot(P_all{k,2},A_all{k,2},colors{k}, ...
        'LineWidth',2,'HandleVisibility','off');

end

axis([0 0.8 0 1.8]);

xlabel('$p$','Interpreter','latex');
ylabel('$a$','Interpreter','latex');

legend('Location','best');
box on;
set(gca,'FontSize',20);

hold off;



function [EV] = eigv(ig,params)

    syms p a

    a1=params(1); a2=params(2);
    a3=params(3); a4=params(4);
    g=params(5);  f=params(6);

    dpdt=-g*p+a1/(1+f*a^2)+(a2*p^2/(1+p^2))/(1+a^2);
    dadt=-a+a4*p^2/(a3^2+p^2);

    [pstr,astr]=ode_roots(ig,params);

    J1=jacobian([dpdt,dadt],p);
    J2=jacobian([dpdt,dadt],a);

    J1=double(subs(J1,{p,a},{pstr,astr}));
    J2=double(subs(J2,{p,a},{pstr,astr}));

    M=[J1(1),J2(1);J1(2),J2(2)];

    [EV,~]=eig(M);

end


function [x,y]=ode_roots(ig,params)

    a1=params(1); a2=params(2);
    a3=params(3); a4=params(4);
    g=params(5);  f=params(6);

    function F=coupled_odes(x)

        F=zeros(2,1);

        F(1)=-g*x(1)+a1/(1+f*x(2)^2) + ...
             a2*x(1)^2/(1+x(1)^2)/(1+x(2)^2);

        F(2)=-x(2)+a4*x(1)^2/(a3^2+x(1)^2);

    end

    options=optimoptions('fsolve','Display','off');

    roots=fsolve(@coupled_odes,ig,options);

    x=roots(1);
    y=roots(2);

end



















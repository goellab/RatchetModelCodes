import functions.Bkr.*

figure;
tau=0.19;
[t,y3] = Bkr([0.025,9.5,0.5,3.5,1.25],0);
y=y3;
h4 = plot(t/(tau*24), y(:,1), 'k', 'LineWidth',2, 'DisplayName', 'Flare');
x = [5.5 5.5]; z = [0.04 0.28];
x1 = [5.3 5.7]; z1 = [0.04 0.04];
x2 = [5.3 5.7]; z2 = [0.28 0.28];
ylim([0 1.4])
yticks([0 0.7 1.4]);
xticks([0 15 30])
xlabel("time (days)", "FontSize", 20)
ylabel("$p$", "Interpreter","latex", "FontSize", 20)
h5 = line(x, z, 'Color', 'black', 'LineStyle','--','LineWidth', 0.5, 'DisplayName', 'Stimulus strength');
line(x1,z1, 'Color', 'black', 'LineWidth', 0.5, "HandleVisibility", "off")
line(x2,z2, 'Color', 'black', 'LineWidth', 0.5, "HandleVisibility", "off")
text(6.5,-0.035,sprintf('\\uparrow'),'HorizontalAlignment','center', 'FontWeight','bold','FontSize',20)
set(gca,'FontSize', 20)
legend([h4 h5], 'Location', 'northeast') 


%% nullclines
a1=0.025; a2=9.5; a3=0.5; a4=3.5; g=1.25;

F1=@(p,a) -g*p + a1 + (a2*p^2/(1+p^2))/(1+a^2);
F2=@(p,a) -a + a4*p^2/(a3^2+p^2);

pstar=0.11276;
astar=0.1694;

ev11=0.8987919;ev12=0.99973708;ev21=0.43837555;ev22=0.02292949;

P1=[]; A1=[];
P2=[]; A2=[];

tmax=1000;
dt=-0.001;
m=tmax/abs(dt);
eps=0.001;

p=pstar+eps*ev11;
a=astar+eps*ev12;
P1 = [P1, p]; A1= [A1, a];

for i = 1:m
    pp = p + dt * F1(p, a);
    aa = a + dt * F2(p, a);

    if pp >= 4 || aa >= 4 
        break;
    end

    if mod(i, 100) == 0
        P1 = [P1, pp];
        A1 = [A1, aa];
    end

    p = pp;
    a = aa;
end


p=pstar-eps*ev11;
a=astar-eps*ev12;

P2 = [P2, p]; A2 = [A2, a];

for i=1:m
    pp=p+dt*F1(p,a);
    aa=a+dt*F2(p,a);

    if pp >= 4 || aa >= 4 
        break;
    end

    if mod(i,100)==0
        P2 = [P2;pp];
        A2 = [A2;aa];
    end

    p = pp;
    a = aa;
end

P = [P1, P2']; A = [A1, A2'];
figure;
plot(P, A, 'k','LineWidth', 1.0, "LineStyle","-","HandleVisibility","off");
hold on

pmax1 = max(P1);   Px1 = [P1(:); flipud(pmax1 * ones(size(P1(:))))]; Ay1 = [A1(:); flipud(A1(:))];   
fill(Px1, Ay1, [0.75 0.75 0.75], 'EdgeColor', 'none')
pmax2 = max(P);   Px2 = [P(:); flipud(pmax2 * ones(size(P(:))))]; Ay2 = [A(:); flipud(A(:))];   
fill(Px2, Ay2, [0.75 0.75 0.75], 'EdgeColor', 'none')


dpdt = @(p, a) -g*p + a1 + (a2 * p.^2 ./ (1 + p.^2)) ./ (1 + a.^2);
dadt = @(p, a) -a + a4 * p.^2 ./ (a3^2 + p.^2);

p_vals = linspace(-0.1, 8, 2000); 
a_vals = linspace(-0.1, 8, 1000);
[p_grid, a_grid] = meshgrid(p_vals, a_vals);

dpdt_vals = dpdt(p_grid, a_grid);
dadt_vals = dadt(p_grid, a_grid);

initial_p1 = 0.32; 
initial_a1 = 0.05; 
tspan = [0, 100]; 
[t, y] = ode45(@(t, y) [dpdt(y(1), y(2)); dadt(y(1), y(2))], tspan, [initial_p1; initial_a1]);

hold on
contour(p_grid, a_grid, dpdt_vals, [0, 0], 'LineColor', ...
    'k', 'LineWidth',1.0, 'LineStyle', '--', 'HandleVisibility', 'Off'); 
contour(p_grid, a_grid, dadt_vals, [0, 0], ...
    'LineColor', 'k','LineWidth',1.0, 'LineStyle', '--', 'HandleVisibility', 'Off'); 
plot(y(:, 1), y(:, 2), 'k', 'LineWidth', 2.0, "HandleVisibility","off");
plot(pstar, astar, 'ko', 'LineWidth', 2.0, 'MarkerSize', 7, 'MarkerFaceColor', 'w');
plot(0.024591,0.0084457,'ko', 'LineWidth', 2.0, 'MarkerSize', 7, 'MarkerFaceColor', 'k')
hold off
box on;
text(0.7, 1.85, '\({p}\prime = 0\)', 'Interpreter','latex','FontSize',20)
text(0.6, 2.8, '\({a}\prime = 0\)', 'Interpreter','latex','FontSize',20)
x1 = [0.255 0.355];
y1 = [0.2 0.2];
annotation('textarrow', x1, y1, 'LineWidth', 2.5, 'LineStyle','--')
x2 = [0.5 0.54];
y2 = [0.24 0.26];
annotation('textarrow',x2,y2, 'LineWidth',0.2)
x3 = [0.8 0.77];
y3 = [0.7 0.73];
annotation('textarrow',x3,y3, 'LineWidth',0.2)
annotation('line',[0.37,0.28],[0.52,0.6], 'LineWidth',1)
text(0.04,1.68,'III', 'FontSize',15, "Interpreter", "latex")
text(0.033,0.225,'II', 'FontSize',15, "Interpreter", "latex")
text(-0.04,0.16,'I', 'FontSize',15, "Interpreter", "latex")

xlabel("$p$", "Interpreter", "latex","FontSize",20)
ylabel("$a$", "Interpreter", "latex","FontSize",20)
axis([-0.2 1.6 0 3])

f=gca;
f.FontSize=20;
box on
import functions.Bkr.*

[t, y1] = Bkr([0.025,8,0.5,3.5,1.25],0);
y = y1; tau = 0.15;
figure;
h0 = plot(t/(tau*24), y(:,1), 'k','LineWidth', 2, 'DisplayName', 'Flare'); hold on
x = [8 8]; y1_line = [0.035 0.32];
h1 = line(x, y1_line, 'Color', 'black', 'LineStyle','--','LineWidth', 0.5, ...
    'DisplayName', 'Stimulus strength');
x1 = [7.9 8.1]; y1 = [0.0375 0.0375];
x2 = [7.9 8.1]; y2 = [0.32 0.32];
line(x1, y1, 'Color', 'black', 'LineWidth', 0.5, 'HandleVisibility', 'off');
line(x2, y2, 'Color', 'black', 'LineWidth', 0.5, 'HandleVisibility', 'off');
annotation('textarrow', [0.25 0.25], [0.28 0.22], ...
    'FontSize', 14, 'Interpreter', 'latex');
text(8.28,-0.035,sprintf('\\uparrow'),'HorizontalAlignment','center', 'FontWeight','bold','FontSize',20)
text(6.2, 0.25, "Baseline", "FontSize", 18, "Interpreter","latex")
xlim([6 12])
ylim([0 1.4])
yticks([0 0.5 1]);
xticks([6 9 12])
xlabel("time (days)", "FontSize", 20)
ylabel("$p$", "Interpreter","latex", "FontSize", 20)
f = gca;
f.FontSize = 20;
legend([h0 h1], 'Location', 'northeast') 


%% nullcline


a1=0.025; a2=8; a3=0.5; a4=3.5; g=1.25; 

F1=@(p,a) -g*p + a1 + (a2*p^2/(1+p^2))/(1+a^2);
F2=@(p,a) -a + a4*p^2/(a3^2+p^2);

pstar = 0.15005;
astar = 0.28918;
ev11=0.90259052;ev12=0.99867104;ev21=0.43050011;ev22=0.05153781;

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

    if pp >= 2 || aa >= 4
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

    if pp >= 2 || aa >= 4
        break;
    end

    if mod(i,100)==0
        P2 = [P2;pp];
        A2 = [A2;aa];
    end

    p = pp;
    a = aa;
end
figure;
plot(P1,A1, 'k', 'LineWidth', 1.0, "LineStyle","-", "HandleVisibility","off");
hold on
plot(P2,A2, 'k', 'LineWidth', 1.0, "LineStyle","-", "HandleVisibility","off");
hold off
xlabel("$p$", "Interpreter", "latex","FontSize",50)
ylabel("$a$", "Interpreter", "latex","FontSize",50)

dpdt = @(p, a) -g*p + a1./(1+a.^2) + (a2 * p.^2 ./ (1 + p.^2)) ./ (1 + a.^2);
dadt = @(p, a) -a + a4 * p.^2 ./ (a3^2 + p.^2);
p_vals = linspace(0, 8, 2000); 
a_vals = linspace(0, 8, 1000);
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
plot(0.29145, 0.88762, 'ko', 'LineWidth', 2.0, 'MarkerSize', 7, 'MarkerFaceColor', 'k');
plot(0.0235, 0.0077, 'ko', 'LineWidth', 2.0, 'MarkerSize', 7, 'MarkerFaceColor', 'k');
plot(0.15377, 0.30243, 'ko', 'LineWidth', 2.0, 'MarkerSize', 7, 'MarkerFaceColor', 'w');
hold off

text(1.2, 1.7, '\({p}\prime = 0\)', 'Interpreter','latex', 'FontSize',20)
text(0.6, 2.8, '\({a}\prime = 0\)', 'Interpreter','latex', 'FontSize',20)

x1 = [0.16 0.28]; x2 = [0.5 0.53]; x3 = [0.56 0.53];
y1 = [0.2 0.2]; y2 = [0.28 0.31]; y3 = [0.7 0.73];
x4 = [0.318 0.228]; y4 = [0.395 0.505];
annotation('textarrow', x1, y1, 'LineWidth', 1, 'LineStyle','-.')
annotation('textarrow',x2,y2, 'LineWidth',0.2)
annotation('textarrow',x3,y3, 'LineWidth',0.2)
annotation('line', x4, y4, 'LineWidth',0.2)
text(-0.012,0.18,'I','FontSize',15,'FontWeight','bold')
text(0.03,0.45,'II','FontSize',15,'FontWeight','bold')
text(0.03,1.3,'III','FontSize',15,'FontWeight','bold')

[p_g, a_g] = meshgrid(linspace(0, 2, 200), linspace(0, 2, 200));
p_v = p_g(:);
a_v = a_g(:);
P2 = P2'; 
A2 = A2';
polygon_p = [P1, fliplr(P2)];
polygon_a = [A1, fliplr(A2)];
[in, on] = inpolygon(p_v, a_v, polygon_p, polygon_a);
hold on
plot(p_v(in), a_v(in), 'k.', 'MarkerSize', 0.5);
hold off

xlabel("$p$", "Interpreter", "latex")
ylabel("$a$", "Interpreter", "latex")

f=gca;
f.FontSize=20;
axis([-0.1 1.6 0 3])

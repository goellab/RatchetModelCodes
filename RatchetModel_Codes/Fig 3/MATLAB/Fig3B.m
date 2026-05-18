import functions.Bkr.*
tau=0.19;
[t,y2] = Bkr([0.1,8,0.5,3.5,1.25],0.8);
y=y2;
figure;
h4 = plot(t/(tau*24), y(:,1), 'k', 'LineWidth',2, 'DisplayName', 'Flare');
x = [5.5 5.5]; z = [0.36 0.62];
x1 = [5.3 5.7]; z1 = [0.62 0.62];
x2 = [5.3 5.7]; z2 = [0.36 0.36];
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




%%% Nullcline
alpha1 = 0.1;
alpha2 = 8;
alpha3 = 0.5;
alpha4 = 3.5;
gamma = 1.25;
dpdt = @(p, a) -gamma * p + (alpha1 + alpha2 * p.^2 ./ (1 + p.^2)) ./ (1 + a.^2);
dadt = @(p, a) -a + alpha4 * p.^2 ./ (alpha3^2 + p.^2);
initial_p1 = 0.69; 
initial_a1 = 0.53;
pstar=0.333764;astar=1.08147;
tspan = [0, 100]; 
[t, y] = ode45(@(t, y) [dpdt(y(1), y(2)); dadt(y(1), y(2))], tspan, [initial_p1; initial_a1]);
p_vals = linspace(0, 8, 2000); 
a_vals = linspace(0, 8, 2000);
[p_grid, a_grid] = meshgrid(p_vals, a_vals);
dpdt_vals = dpdt(p_grid, a_grid);
dadt_vals = dadt(p_grid, a_grid);
figure;
hold on
contour(p_grid, a_grid, dpdt_vals, [0, 0], 'LineColor', ...
    'k', 'LineWidth',1.0, 'LineStyle', '--', 'HandleVisibility', 'Off'); 
contour(p_grid, a_grid, dadt_vals, [0, 0], ...
    'LineColor', 'k','LineWidth', 1.0, 'LineStyle', '--', 'HandleVisibility', 'Off'); 
plot(y(:, 1), y(:, 2), 'k', 'LineWidth', 2.0, "HandleVisibility","off");
plot(pstar, astar, 'ko', 'LineWidth', 2, 'MarkerSize', 10, 'MarkerFaceColor', 'k');
hold off
text(0.5, 2.6, '\({a}\prime = 0\)', 'Interpreter','latex', 'FontSize',20)
text(1.2, 1.7, '\({p}\prime = 0\)', 'Interpreter','latex', 'FontSize',20)
x1 = [0.39 0.52]; y1=[0.44 0.34];
annotation('textarrow',x1,y1, 'LineWidth', 2.5, 'LineStyle','--')
x2 = [0.5 0.54];
y2 = [0.26 0.28];
annotation('textarrow',x2,y2, 'LineWidth',0.2)
x3 = [0.7 0.67];
y3 = [0.7 0.73];
annotation('textarrow',x3,y3, 'LineWidth',0.2)
xlabel("$p$", "Interpreter", "latex", "FontSize", 20)
ylabel("$a$", "Interpreter", "latex", "FontSize", 20)
axis([-0.2 1.6 0 3])
annotation('line',[0.34,0.22],[0.446,0.446], 'LineWidth',1)
text(-0.11,1.02,'III', 'FontSize',15, "Interpreter", "latex")
box on
f=gca;
f.FontSize=20;

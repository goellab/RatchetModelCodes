alpha1 = 0.025;
alpha2 = 8;
alpha3 = 0.5;
alpha4 = 3.5;
gamma = 1.25;

dpdt = @(p, a) -gamma * p + (alpha1 + alpha2 * p.^2 ./ (1 + p.^2)) ./ (1 + a.^2);
dadt = @(p, a) -a + alpha4 * p.^2 ./ (alpha3^2 + p.^2);

p_vals = linspace(0, 1, 400); 
a_vals = linspace(0, 2.2, 400);
[p_grid, a_grid] = meshgrid(p_vals, a_vals);


dpdt_vals = dpdt(p_grid, a_grid);
dadt_vals = dadt(p_grid, a_grid);


figure;
contour(p_grid, a_grid, dpdt_vals, [0, 0], 'k', HandleVisibility='off'); 
hold on;
contour(p_grid, a_grid, dadt_vals, [0, 0], 'k',  HandleVisibility='off'); 
xlabel('p');
ylabel('a');

grid on;

axis([0 1 0 2.2]);
initial_p1 = 0.3235; 
initial_a1 = 0.0077; 
tspan = [0, 100]; 
[t, y] = ode45(@(t, y) [dpdt(y(1), y(2)); dadt(y(1), y(2))], tspan, [initial_p1; initial_a1]);
plot(y(:, 1), y(:, 2), 'k:', 'LineWidth', 1, 'DisplayName', 'Trajectory');
legend('Trajectory');
legend('Location', 'best');
annotation('textbox', [0.3, 0.1, 0.1, 0.1], 'String', 'I','FitBoxToText', 'on', 'EdgeColor', 'none');
annotation('textbox', [0.8, 0.3, 0.1, 0.1], 'String', 'II','FitBoxToText', 'on', 'EdgeColor', 'none');
annotation('textbox', [0.85, 0.7, 0.1, 0.1], 'String', 'III','FitBoxToText', 'on', 'EdgeColor', 'none');
annotation('textbox', [0.3, 0.8, 0.1, 0.1], 'String', 'IV','FitBoxToText', 'on', 'EdgeColor', 'none');
hold off;

alpha2_values = [5, 8, 15, 30];
gamma=1.25;
alpha2=8;
alpha1=0.025;
alpha3=0.5;
alpha4=3.5;
figure;

p_vals = linspace(0, 1, 400); 
a_vals = linspace(0, 2.2, 400);
[p_grid, a_grid] = meshgrid(p_vals, a_vals);


for i =1:length(alpha2_values)
    alpha2 = alpha2_values(i);
    

    dpdt = @(p, a) -gamma * p + (alpha1 + alpha2 * p.^2 ./ (1 + p.^2)) ./ (1 + a.^2);
    dadt = @(p, a) -a + alpha4 * p.^2 ./ (alpha3^2 + p.^2);
    

    dpdt_vals = dpdt(p_grid, a_grid);
    dadt_vals = dadt(p_grid, a_grid);
    

    contour(p_grid, a_grid, dpdt_vals, [0, 0], 'LineColor', 'k', 'LineWidth',1.5, 'LineStyle', '--');
    hold on;
    contour(p_grid, a_grid, dadt_vals, [0, 0], 'LineColor', 'k', 'LineWidth',1.5);
    lgd=legend('dp/dt = 0', 'da/dt = 0', "Interpreter", "Latex");
 
    fontsize(lgd, 15, 'points')
    legend('Location', 'best');

end

annotation('textbox', [0.6, 0.25, 0.1, 0.1], 'String', '\alpha_2 = 5', 'FitBoxToText', 'on', 'EdgeColor', 'none');
annotation('textbox', [0.6, 0.4, 0.1, 0.1], 'String', '\alpha_2 = 8', 'FitBoxToText', 'on', 'EdgeColor', 'none');
annotation('textbox', [0.4, 0.5, 0.1, 0.1], 'String', '\alpha_2 = 15', 'FitBoxToText', 'on', 'EdgeColor', 'none');
annotation('textbox', [0.4, 0.8, 0.1, 0.1], 'String', '\alpha_2 = 30', 'FitBoxToText', 'on', 'EdgeColor', 'none');

xlabel('p');
ylabel('a');
title('Nullclines');
grid on;
axis([0 0.6 0 2]);

